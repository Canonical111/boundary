"""Check integrity, identifiers, exports and links. Does not execute any fits."""
import ast
import csv
import hashlib
import itertools
import json
import re
import xml.etree.ElementTree as ET

from build_explorer import ROOT, outputs, rows
from check_prl import check_prl, require


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def manifest():
    records = rows("manifest")
    data = ROOT / "data"
    files = {str(p.relative_to(data)) for p in data.rglob("*.csv")} - {"manifest.csv"}
    require(files == {r["file"] for r in records} and len(records) == len(files), "Manifest coverage")
    for row in records:
        path = data / row["file"]
        require(digest(path) == row["sha256"], f"Checksum mismatch in {path}")
        with path.open(encoding="utf-8-sig", newline="") as f:
            reader = csv.reader(f)
            header = next(reader)
            require(len(set(header)) == len(header) == int(row["columns"]), f"Header in {path}")
            count = 0
            for count, fields in enumerate(reader, 1):
                require(len(fields) == len(header), f"Width in {path} at record {count}")
            require(count == int(row["rows"]), f"Row count in {path}")
    print(f"Verified {len(records)} data tables against the manifest.")


def legacy_catalogue():
    """Keep the original checks against the five archived calculation keys."""
    legacy = rows("legacy/theories")
    sizes = {r["theory"]: int(r["scalar_count_Delta_lt_2"]) for r in legacy}
    require(len(legacy) == 5 and sizes == {"C117": 11, "C148": 13, "X": 13, "T": 13, "T_gauged": 15},
            "Legacy theory list")
    scalars = rows("legacy/relevant_scalars")
    expected = {(k, str(i)) for k, n in sizes.items() for i in range(1, n+1)}
    for table, total in [("relevant_scalars", 65), ("lattice_comparison", 65), ("boundaries", 34),
                         ("spinning_below_3", 58), ("scalar_OPE", 2331)]:
        records = rows("legacy/" + table)
        require(len(records) == total and {r["theory"] for r in records} == set(sizes), table)
        if table in ("relevant_scalars", "lattice_comparison"):
            require({(r["theory"], r["i"]) for r in records} == expected, f"Rank mismatch in {table}")
        for r in records:
            for name in (r.get("source") or r.get("spectrum_source")).split(" + "):
                require((ROOT / "data" / name).is_file(), f"Missing source table {name}")

    def key(k, r):
        return k, r["i"], r["j"], r["k"]

    tensor = {key(r["theory"], r): r["C"] for r in rows("legacy/scalar_OPE")}
    triples = {(k, *t) for k, n in sizes.items() for t in
               itertools.combinations_with_replacement(map(str, range(1, n+1)), 3)}
    require(set(tensor) == triples, "Duplicate or missing triple")
    for s in scalars:
        require(tensor[s["theory"], s["i"], s["i"], s["i"]] == s["C_iii"], "Self-coupling conflict")
    sources = {}
    for theory, source in [("C117", "C117/Oy19_scalar"), ("C148", "C148/relevant_opes"),
                           ("X", "X/exact_scalar_ope"), (None, "T/working_cubics")]:
        for r in rows(source):
            k = theory or {"orb": "T_gauged", "parent": "T"}[r["side"]]
            sources[key(k, r)] = r["value" if k == "X" else "C"]
    require(sources == tensor, "Detail tables and combined tensor disagree")
    require([r["slot"] for r in rows("C117/bt105")] == list(map(str, range(246))), "Conditional bands")
    require({r["X"] for r in rows("C117/g_factors")} == set("ABCDEFGH"), "Boundary representatives")
    require(len(rows("C148/arc455")) == 455 and len(rows("T/invariant_OPE_comparison")) == 120,
            "Amplitude comparisons")
    print("Verified five spectra, all 2,331 scalar triples and their source tables.")


def gauging():
    pairs = {"cold", "identified", "full", "fixed_boundary", "fixed_joint", "fixed_identified"}
    sizes = {"light": "22", "test": "98", "all": "120", "g": "8", "b0": "64"}
    tests = rows("T/transfer_tests")
    expected = {(p, t, n) for p in pairs for t, n in sizes.items()}
    actual = {(r["pair"], r["test"], r["n"]) for r in tests}
    require(len(tests) == len(expected) and actual == expected, "Incomplete gauging table")
    moving = [r["use"] for r in rows("T/moving_transfer")]
    require(moving.count("sign") == 8 and moving.count("test") == 14, "Moving fit split")
    spectra = {side: [r for r in rows("T/working_scalars")
                      if r["side"] == side and r["sector"] == "E"] for side in ("parent", "orb")}
    shared = {p["i"]: q["i"] for p in spectra["parent"] for q in spectra["orb"]
              if p["field"] == q["field"]}
    require(len(shared) == 8 and len(set(shared.values())) == 8, "Common scalar map")
    triples = {tuple(r[f"parent_{i}"] for i in "ijk") for r in rows("T/invariant_OPE_comparison")}
    require(triples == set(itertools.combinations_with_replacement(shared, 3)), "Incomplete common tensor")
    for r in rows("T/invariant_OPE_comparison"):
        require(all(shared[r[f"parent_{i}"]] == r[f"orb_{i}"] for i in "ijk"), "Rank map")
    for side in ("parent", "orbifold"):
        strips = [r for r in rows("T/strips") if r["sector"] == side]
        require(len({r["edge"] for r in strips}) == len(strips) == 21, f"Strip coverage for {side}")
    require(len([r for r in rows("T/main_transfer") if r["test"] == "gauging"]) == 16, "Triangle count")
    print("Verified six gauging comparisons, the common field map and both strip catalogues.")


def examples():
    folder = ROOT / "examples/c148"
    for name in ["full56_s3", "full52_s4"]:
        model_path = folder / f"{name}.json"
        model = json.loads(model_path.read_text(encoding="utf-8"))
        summary = read_csv(folder / f"{name}.csv")
        residuals = read_csv(folder / f"{name}_rows.csv")
        require({r["sha256"] for r in summary} == {digest(model_path)}, f"Model digest for {name}")
        require({r["word"] for r in residuals} == set(model["words"]), f"Missing orderings for {name}")
        require(len({(r["word"], r["order"]) for r in residuals}) == len(residuals), f"Duplicate in {name}")
        bands = {r["band"]: int(r["rows"]) for r in summary}
        split = 2 * model["metadata"]["K"]
        require({int(r["last"]) for r in summary} == {split - 1}, f"Fitted orders for {name}")
        fitted = [r for r in residuals if int(r["order"]) < split]
        extra = [r for r in residuals if int(r["order"]) >= split]
        require(len(fitted) == bands["fit"] and len(extra) == bands["next8"], f"Row split in {name}")
        require({int(r["order"]) for r in extra} == set(range(split, split + 8)), f"Extra orders in {name}")
    print("Verified saved inputs and residual indices for both crossing examples.")


def explorer():
    """Verify what a reader actually has in the standalone HTML file."""
    page = (ROOT / "explorer.html").read_text(encoding="utf-8")
    match = re.search(r'<script id="data" type="application/json">(.*?)</script>', page, re.S)
    require(match, "Missing offline explorer data")
    models = json.loads(match[1])
    require(list(models) == [f"T{i}" for i in range(1, 18)], "Explorer theory order")
    for r in rows("theories"):
        t = r["theory"]
        model = models[t]
        require(all(model[k] == v for k, v in r.items()),
                f"Explorer identifiers for {t}")
        n = int(r["scalar_count_Delta_lt_2"])
        count = int(r["boundary_count"] or 0)
        require(len(model["scalars"]) == n and len(model["ends"]) == count and
                len(model["pairs"]) == count * (count + 1) // 2, f"Explorer coverage for {t}")
        require([x["Delta_work"] for x in model["scalars"][:2]] ==
                [r["scalar_gap"], r["second_scalar"]], f"Explorer scalar order for {t}")
        require(len(model["cubic"]) == (n * (n + 1) * (n + 2) // 6 if count else 0),
                f"Explorer coupling coverage for {t}")
        if not count:
            require(n + len(model["spin"]) == int(r["primary_count_Delta_lt_2"]),
                    f"Signed spectrum for {t}")
    displayed = [{**entry, "theory": t} for t, m in models.items() for entry in m["ends"]]
    require(displayed == rows("boundaries"), "Explorer boundary labels and fits")


def presentation():
    for p in ROOT.rglob("*.md"):
        if ".venv" in p.parts:
            continue
        for ref in re.findall(r"\]\(([^)]+)\)", p.read_text(encoding="utf-8")):
            if ref.startswith(("https://", "#")):
                continue
            dest = (p.parent / ref.split("#")[0]).resolve()
            require(dest.is_relative_to(ROOT) and dest.exists(), f"Broken local link in {p} to {ref}")
    for p in (ROOT / "tools").glob("*.py"):
        ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
    ast.parse((ROOT / "examples/c148/audit_engine.py").read_text(encoding="utf-8"))
    for p, content in outputs().items():
        require(p.read_text(encoding="utf-8") == content, f"Stale {p.name}. Run python3 tools/build_explorer.py")
    require(len(ET.parse(ROOT / "docs/scalars.svg").findall(".//{*}circle")) == 65, "SVG count")
    explorer()
    print("Verified local links, Python syntax and both generated views.")


if __name__ == "__main__":
    manifest()
    legacy_catalogue()
    check_prl()
    gauging()
    examples()
    presentation()
