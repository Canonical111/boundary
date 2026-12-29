"""Verify the PRL numbering and the joins to the legacy fits without running any fits."""
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
from itertools import combinations_with_replacement
from math import isclose, sqrt

from build_explorer import ROOT, rows


COMPANION = {"T1": "C117", "T2": "C148", "T3": "X", "T4": "T_gauged", "T5": "T"}
BRANE_KEYS = {**COMPANION, "T3": "C162"}
COUNTS = dict(zip(COMPANION, (45, 49, 140, 77, 73)))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def prl(table):
    return rows("prl-v2/" + table)


def index(records, *fields):
    result = {}
    for r in records:
        key = tuple(r[f] for f in fields)
        if len(key) == 1:
            key = key[0]
        require(key not in result, f"Duplicate {fields}: {key}")
        result[key] = r
    return result


def catalogue():
    tables = {p.name: p.read_bytes() for p in (ROOT / "data/prl-v2").glob("*.csv")}
    published = {p.name: p.read_bytes() for p in (ROOT / "v2/data").glob("*.csv")}
    require(len(tables) == 33 and tables == published, "Manuscript tables differ from v2/data")
    cat = index(prl("catalogue"), "theory")
    theories = index(rows("theories"), "theory")
    first = index(prl("first-scalars"), "theory")
    modular = index(prl("modular-counts"), "theory")
    require(list(cat) == list(theories) == list(first) == list(modular) ==
            [f"T{i}" for i in range(1, 18)], "PRL theory order")
    previous = "T1 T2 T3 T5 T4 T6 T8 T7 T9 T10 T13 T12 T11 T14 T15 T16 T17".split()
    sources = "T1 T2 T3 T4hat T4 C Lhat L G D W V O R39 K440 B372 B372hat".split()
    require([r["previous_v2"] for r in cat.values()] == previous, "Previous v2 numbering")
    require([r["source_id"] for r in cat.values()] == sources, "Calculation IDs")
    families = {r["family"] for r in cat.values()}
    require(len(families) == 10, "Central charge groups")
    for family in families:
        group = [r for r in cat.values() if r["family"] == family]
        charges = [Decimal(r["c_fit"]) for r in group]
        require(group[0]["theory"] == family and max(charges) - min(charges) < Decimal("1e-6"),
                f"Central charge group {family}")
    order = [(Decimal(cat[r["family"]]["c_fit"]), Decimal(r["scalar_gap"])) for r in cat.values()]
    require(order == sorted(order), "Order by central charge group and fitted gap")

    gaps = {r["label"]: (r["c"], r["gap"]) for r in prl("gaps")}
    light = prl("light-primaries")
    scalars = prl("scalars")
    bands = Counter(r["theory"] for r in prl("modular-bands"))
    require(len(light) == 321 and sum(bands.values()) == 547, "Modular spectrum coverage")
    for t, r in cat.items():
        export = theories[t]
        require(r.items() <= export.items() and r["companion_key"] == COMPANION.get(t, "")
                and export["brane_key"] == BRANE_KEYS.get(t, ""), f"Theory aliases for {t}")
        require(export["boundary_count"] == str(COUNTS.get(t, "")), f"Boundary coverage for {t}")
        require(gaps.pop(t) == (r["c_fit"], r["scalar_gap"]), f"Gap plot for {t}")
        levels = [x for x in light if x["theory"] == t]
        spinless = [x["dimension"] for x in levels if x["spin"] == "0"]
        require(str(len(levels)) == modular[t]["n_below_2"] == export["primary_count_Delta_lt_2"]
                and str(len(spinless)) == export["scalar_count_Delta_lt_2"]
                and str(bands[t]) == modular[t]["required_slots"], f"Primary counts for {t}")
        # Table II supplies the more precise first two scalar values for T1–T5.
        values = [x["Delta_bootstrap"] for x in scalars if x["theory"] == t] or spinless
        require(sorted(values, key=Decimal)[:2] == [first[t]["first"], first[t]["second"]]
                == [r["scalar_gap"], r["second_scalar"]], f"First two scalar ranks for {t}")
        for field in ("Z2_orbifold", "Z3_orbifold", "S3_orbifold"):
            target = r[field]
            if target:
                require(cat[target]["family"] == r["family"] and
                        (field == "S3_orbifold" or cat[target][field] == t), f"{field} for {t}")
    rational = {x["label"]: (str(float(Fraction(x["c_exact"]))), str(float(Fraction(x["gap_exact"]))))
                for x in prl("rational-gaps")}
    require(len(rational) == 6 and gaps == rational, "Rational gap plot")
    pairs = prl("involutions")
    expected = {frozenset((a, b)) for a, b in combinations_with_replacement(cat, 2)
                if cat[a]["family"] == cat[b]["family"]}
    require(len(pairs) == 27 and {frozenset((r["left"], r["right"])) for r in pairs} == expected,
            "Involution coverage")
    for r in pairs:
        require((int(r["surviving"]) > 0) == (cat[r["left"]]["Z2_orbifold"] == r["right"]),
                f"Involution {r['left']}, {r['right']}")
    return cat


def light_data():
    # Compare every source value, including signs, zero entries and fit identifiers.
    for table in ("relevant_scalars", "scalar_OPE", "spinning_below_3", "lattice_summary",
                  "lattice_comparison"):
        old = rows("legacy/" + table)
        expected = [dict(r, theory=t, companion_key=key) for t, key in COMPANION.items()
                    for r in old if r["theory"] == key]
        require(len(expected) == len(old) and rows(table) == expected, f"Legacy mapping in {table}")
    scalars = index(prl("scalars"), "theory", "rank")
    require(len(scalars) == 65, "Table II scalar count")
    for table in ("relevant_scalars", "lattice_comparison"):
        for r in rows(table):
            s = scalars[r["theory"], r["i"]]
            require((r["Delta_work"], r["sector"]) == (s["Delta_bootstrap"], s["sector"]) and
                    (table != "lattice_comparison" or r["lattice"] == s["Delta_TNR"]),
                    f"Table II mismatch in {table} for {r['theory']} rank {r['i']}")


def lattice(cat):
    models = prl("lattice-models")
    levels = prl("lattice-levels")
    comparisons = index(prl("lattice-comparisons"), "theory", "chi")
    targets = {"T6", "T9", "T10", "T14", "T16"}
    require(set(comparisons) == {(t, chi) for t in targets for chi in ("28", "32", "36")}
            and len(levels) == 240, "Table S2 coverage")
    for (t, chi), r in comparisons.items():
        data = [x for x in levels if x["theory"] == t and x["chi"] == chi]
        require(abs(float(r["gap_pred"]) - float(cat[t]["scalar_gap"])) < 3e-5 and
                max(int(x["j"]) for x in models if x["theory"] == t) + 1 == int(r["states"]) and
                len(data) == 16 and data[0]["forecast"] == r["gap_pred"], f"Table S2 {t}, chi={chi}")


def twists():
    """Reconstruct the T1 twist minima from the two charge sectors."""
    ranks = prl("T1-twist-ranks")
    require(Counter(r["kind"] for r in ranks) == {"rank": 297, "bound": 4} and
            sum(bool(r["input_lower"] and r["input_upper"]) for r in ranks) == 291, "T1 twist ranks")
    first = index(prl("first-twists"), "theory", "spin")
    require(len(first) == 54, "First twist coverage")
    for t, last, fitted in (("T1", 31, 20), ("T2", 21, 11)):
        for j in range(last + 1):
            r = first[t, str(j)]
            n = 178 if t == "T2" else 291 if j <= 20 else 245
            require(0 < Decimal(r["lower"]) <= Decimal(r["upper"]) and int(r["input_ranks"]) == n
                    and bool(r["mixed_fit"]) == bool(r["fit"]) == (j <= fitted), f"Twist {t}, spin {j}")
            if t == "T1" and j <= 20:
                pair = [x for x in ranks if int(x["spin"]) == j and
                        (x["rank"] == "1" or x["kind"] == "bound")]
                require(sorted(x["Z2"] for x in pair) == ["-1", "1"] and
                        Decimal(r["lower"]) > Decimal(r["theta"]), f"T1 twist sectors at spin {j}")
                for src, dst in (("lower", "lower"), ("upper", "upper"), ("first_fit", "mixed_fit")):
                    require(min(Decimal(x[src]) for x in pair) == Decimal(r[dst]),
                            f"T1 minimum {dst} at spin {j}")


def triple(group, fixed):
    """Check a T1 duality triple or a T4/T5 triple split across the gauging."""
    members = index(group, "position")
    require(set(members) == {"pair+", "pair-", fixed}, f"Invalid triple {group[0]['orbit']}")
    plus, minus, middle = (members[p] for p in ("pair+", "pair-", fixed))
    require(plus["theory"] == minus["theory"] and
            (plus["theory"] == middle["theory"]) == (fixed == "dual") and
            (plus["g"], plus["h_first"]) == (minus["g"], minus["h_first"]) and
            isclose(float(middle["g"]) / float(plus["g"]), sqrt(2), rel_tol=1e-12),
            f"Orbit relations for {plus['orbit']}")


def t1_labels(ends):
    mapping = index(prl("T1-boundary-labels"), "label")
    require(len(mapping) == len(index(mapping.values(), "legacy_label")) == 45, "T1 aliases")
    last_g = 0
    for i in range(1, 16):
        orbit = f"A{i:02d}"
        p, m, d = (orbit + suffix for suffix in ("+", "-", "_0"))
        triple([ends["T1", label] for label in (p, m, d)], "dual")
        for label, pos, eta, n1, n2 in [(p, "pair+", m, d, ""), (m, "pair-", p, d, ""),
                                         (d, "dual", d, p, m)]:
            link, r = mapping[label], ends["T1", label]
            require(link["orbit"] == r["orbit"] == orbit and link["position"] == r["position"] == pos
                    and link["legacy_label"] == r["legacy_label"], f"T1 alias for {label}")
            for field, value in (("eta_image", eta), ("N_image_1", n1), ("N_image_2", n2)):
                require(link[field] == r[field] == value, f"{field} for {label}")
        legacy = mapping[p]["legacy_orbit"]
        require(mapping[m]["legacy_orbit"] == mapping[d]["legacy_orbit"] == legacy
                and mapping[p]["legacy_label"] == legacy + "+"
                and mapping[m]["legacy_label"] == legacy + "−", f"T1 legacy signs for {orbit}")
        g = float(ends["T1", p]["g"])
        require(g > last_g, f"T1 triple order for {orbit}")
        last_g = g
    stable = {b for (t, b), r in ends.items() if t == "T1" and float(r["h_first"]) > 1}
    require(stable == {"A01+", "A01-", "A01_0", "A02+", "A02-"}, "Stable T1 boundaries")


def boundaries():
    ends = index(rows("boundaries"), "theory", "boundary")
    original = index(prl("branes"), "theory", "label")
    counts = index(prl("counts"), "theory")
    require(set(ends) == set(original) and Counter(t for t, b in ends) == COUNTS, "Boundary keys")
    require(list(counts) == list(COMPANION), "Boundary theories")
    t1_labels(ends)
    orbits = defaultdict(list)
    archive = index(rows("legacy/boundaries"), "theory", "boundary")
    linked = Counter()
    for (t, b), r in ends.items():
        src = original[t, b].copy()
        src["boundary"], src["h_first"] = src.pop("label"), src.pop("gap")
        require(src.items() <= r.items(), f"PRL boundary values for {t} {b}")
        require(r["companion_key"] == COMPANION[t] and r["archive_status"], f"Provenance for {t} {b}")
        if t != "T1":
            require(r["legacy_label"] == b and not any(r[k] for k in ("eta_image", "N_image_1", "N_image_2")),
                    f"Legacy label for {t} {b}")
        # The old C117 table stored one row per exchanged pair.
        name = r["legacy_label"].rstrip("+−") if t == "T1" else b
        alias = (COMPANION[t], name)
        require(r["companion_boundary"] == (name if alias in archive else ""), f"Companion link {t} {b}")
        if alias in archive:
            # The legacy fit is independent. Check the identification, not exact equality.
            require(abs(float(archive[alias]["g"]) - float(r["g"])) < 1e-5, f"Legacy g for {t} {b}")
            linked[alias] += 1
        inside = Decimal(r["g"]) <= Decimal(counts[t]["G"])
        require(r["checked_range"] == str(int(inside)), f"Checked range for {t} {b}")
        if t in ("T3", "T4", "T5"):
            orbits["T3" if t == "T3" else "T4/T5", r["orbit"]].append(r)
    require(linked == {k: 2 if k[0] == "C117" and k[1] in "BCEF" else 1 for k in archive}
            and sum(linked.values()) == 38, "Companion boundary coverage")
    require([k for k, r in ends.items() if r["archive_status"] == "less secure"] == [("T2", "AD")],
            "v22 candidate caveat")
    require(Counter(family for family, orbit in orbits) == {"T3": 35, "T4/T5": 50}, "Orbit coverage")
    for (family, orbit), group in orbits.items():
        if family == "T3":
            require(sorted(r["position"] for r in group) == ["1", "L", "M", "N"], f"T3 quartet {orbit}")
        else:
            triple(group, "fixed")
    for t, c in counts.items():
        data = [r for (theory, b), r in ends.items() if theory == t]
        generators = sum(r["position"] in ("1", "pair+") for r in data)
        require(len(data) == int(c["count"]) and generators == int(c["generators"]) and
                sum(int(r["checked_range"]) for r in data) == int(c["through_G"]), f"Counts for {t}")
    require(sum(int(r["checked_range"]) for r in ends.values()) == 78 and
            sum(int(r["direct_vacuum_test"]) for r in ends.values()) == 261, "Boundary test totals")
    return ends


def strips(ends):
    t1 = index(rows("../v2/t1/pairs"), "first", "second")
    missing = {(t, a, b) for t in COUNTS for a, b in combinations_with_replacement(
        sorted(label for theory, label in ends if theory == t), 2)}
    require(len(missing) == 17834, "Annulus count")
    for r in rows("annuli"):
        t = r["theory"]
        if t == "T1":
            source = t1.pop((r["first"], r["second"]))
            require(source.items() <= r.items(), "T1 strip differs from v2/t1/pairs.csv")
        a, b = sorted((r["first"], r["second"]))
        require((t, a, b) in missing, f"Unknown or duplicate annulus {t} {a} {b}")
        missing.remove((t, a, b))
        require(r["vac"] == str(int(a == b)), f"Vacuum for {t} {a} {b}")
        require(all(0 <= float(r[k]) <= 1.32e-7 for k in ("peak", "peak_alt")),
                f"Trace discrepancy for {t} {a} {b}")
        if a == b:
            s = ends[t, a]
            require((r["gap"], r["gap_alt"]) == (s["h_first"], s["gap_alternative"]),
                    f"Self-strip gaps for {t} {a}")
    require(not missing, f"{len(missing)} missing annuli")
    require(not t1, "Unmatched T1 annuli")
    probes = Counter(r["theory"] for r in prl("boundary-ope"))
    ope = index(rows("boundary_ope_index"), "theory", "boundary")
    require(set(ope) == {("T1", "A01_0"), ("T2", "A")} and probes == {"T1": 1624, "T2": 2380},
            "Boundary OPE strips")
    for (t, b), r in ope.items():
        require((t, b) in ends and int(r["rows"]) == probes[t], f"Boundary OPE for {t} {b}")


def check_prl():
    cat = catalogue()
    light_data()
    lattice(cat)
    twists()
    strips(boundaries())
    print("Verified 17 PRL theories, 384 boundaries, 17,834 annuli and links to the legacy fits.")


if __name__ == "__main__":
    check_prl()
