"""Recompute the manuscript's comparisons from the archived numerical inputs."""

import cmath
from fractions import Fraction
from itertools import combinations
import json
import math
from statistics import median

from build_explorer import ROOT, rows
from check import require


def read_json(path):
    return json.loads((ROOT / "data" / path).read_text(encoding="utf-8"))


def reduced_partition(c, levels, tau):
    """Eta-reduced partition function, with the vacuum null state subtracted."""
    x, y = tau.real, tau.imag
    vacuum = abs(1 - cmath.exp(2j * math.pi * tau)) ** 2
    tail = math.fsum(
        n * math.exp(-2 * math.pi * y * delta) * math.cos(2 * math.pi * x * spin)
        for delta, spin, n in levels
    )
    return math.sqrt(y) * math.exp(2 * math.pi * y * (c - 1) / 12) * (vacuum + tail)


def modular_checks():
    forecast = read_json("C117/disk_forecast.json")
    levels = [(r["D"], r["J"], 1) for r in forecast["spectrum"]]
    require(len(levels) == 96 and all(0 < d < 5.75 for d, _, _ in levels),
            "C117 frozen spectrum")
    moduli = [1j, 1.05j, 1.1j, 1.2j, .15 + 1.02j, .27 + .97j, .40 + .99j, .5 + .87j]
    c = forecast["c"]
    mismatch = max(abs(1 - reduced_partition(c, levels, -1 / tau) /
                       reduced_partition(c, levels, tau)) for tau in moduli)
    require(8e-12 < mismatch < 8.05e-12, "C117 frozen modular residual")
    print(f"T1 (C117) frozen torus, maximum relative S mismatch: {mismatch:.4g}")

    forecast = read_json("C148/torus_forecast.json")
    c = float(forecast["c"])
    levels = [(float(r["D"]), r["J"], r["multiplicity"]) for r in forecast["levels"]]
    require(len(levels) == 86 and sum(n for _, _, n in levels) == 144,
            "C148 frozen spectrum")
    first = min(level for level in levels if level[1] == 1)
    control = [(d, 0 if (d, j, n) == first else j, n) for d, j, n in levels]
    tau = .25 + .85j
    original, replaced = (reduced_partition(c, spectrum, tau) -
                          reduced_partition(c, spectrum, -1 / tau)
                          for spectrum in (levels, control))
    require(-2.2e-11 < original < -2e-11 and .00211 < replaced < .00212,
            "C148 spin replacement")
    print(f"T2 (C148) frozen torus, original and spin-replaced S differences: "
          f"{original:.4g}, {replaced:.6g}")


def c117_checks():
    for probes, expected in [(3, 1.63618e-10), (4, 2.71554e-8)]:
        comparisons = [r for r in rows(f"C117/order_disorder_{probes}probe")
                       if r["J"] == "0" and r["k"] == "2" and int(r["order"]) <= 5]
        require(len(comparisons) == 5, "C117 order and disorder matches")
        difference = max(abs(float(r["ordinary_odd"]) - float(r["invariant_twist"]))
                         for r in comparisons)
        require(math.isclose(difference, expected, rel_tol=1e-5), "C117 order and disorder")
        print(f"T1 (C117) order and disorder, {probes} probes: {difference:.5g}")

    signs = [r for r in rows("lattice/C117/relative_signs") if r["tag"] == "final"]
    require(sum(len(r["TNR_signs"]) for r in signs) == 42 and
            all(r["TNR_signs"] == r["early_bootstrap_signs"] for r in signs),
            "C117 lattice relative signs")
    levels = rows("C117/levels_below_6_536")
    nearby = [(a, b) for a, b in combinations(levels, 2) if a["J"] == b["J"] and
              abs(float(a["D"]) - float(b["D"])) < .1]
    require(len(nearby) == 20 and all(a["charge"] != b["charge"] for a, b in nearby),
            "C117 same-spin spacing")
    print("T1 (C117) lattice signs: 42 of 42. Nearby same-spin pairs in different sectors: 20 of 20.")

    scalars = rows("C117/neutral_before_duality")
    duality_signs = dict(zip(("2", "3", "6", "7", "9", "10"), (1, -1) * 3))
    allowed, forbidden = [], []
    for r in scalars:
        bucket = allowed if math.prod(duality_signs[r[k]] for k in "ijk") > 0 else forbidden
        bucket.append(abs(float(r["C"])))
    require(len(allowed) == len(forbidden) == 28 and
            max(forbidden) < 7.9e-9 and round(min(allowed), 4) == .0126,
            "C117 duality signs")
    print(f"T1 (C117) pre-duality fit, largest forbidden and smallest allowed: "
          f"{max(forbidden):.5g}, {min(allowed):.5g}")

    overlaps = {r["boundary"]: float(r["g"]) for r in rows("C117/g_factors_ordinary")}
    ratios = [overlaps[a] / overlaps[b] for a, b in ("AB", "DC")]
    require([round(r, 8) for r in ratios] == [1.41421353, 1.41421360], "C117 free ratios")
    print(f"T1 (C117) pre-duality ratios for A01 and A02: {ratios[0]:.8f}, {ratios[1]:.8f}")

    hypothesis = read_json("C117/spectral_hypothesis.json")
    bands = rows("C117/bt105")
    require(len(hypothesis["D"]) == len(bands) == 246, "C117 input bands")
    by_spin = {}
    for r in rows("C117/gaps_final"):
        j, lo, hi = int(r["J"]), Fraction(r["lo"]), Fraction(r["hi"])
        require(0 <= lo <= hi and ((lo > 0 or r["lower_open"] == "True") == (j <= 24)),
                "C117 reported twist interval")
        by_spin.setdefault(j, []).append((lo, hi))
    twists = [f"{float(min(a for a, _ in by_spin[j])):.6f}" for j in range(1, 10)]
    require(twists == "0.268210 0.045235 0.023218 0.099542 0.036062 0.045553 0.077736 "
                     "0.019470 0.035541".split(), "C117 reported lowest twists")
    print("T1 (C117) conditional twist table, spins 1–9: " + ", ".join(twists))


def symmetry_checks():
    disk = rows("C148/arc455")
    require(len(disk) == 455 and all(float(r["disk"]) * float(r["sphere"]) > 0 for r in disk),
            "C148 disk and sphere signs")
    typical = median(abs(float(r["disk"]) - float(r["sphere"])) for r in disk)
    require(math.isclose(typical, 6.37e-5, rel_tol=.01), "C148 disk and sphere median")
    print(f"T2 (C148) disk and sphere: 455 agreeing signs, median absolute difference {typical:.4g}")

    tensor = rows("X/unrestricted_scalar_ope")
    forbidden, allowed = ([abs(float(r["value"])) for r in tensor if r["allowed"] == label]
                          for label in ("0", "1"))
    require(len(forbidden) == 129 and len(allowed) == 326 and
            max(forbidden) < 6.9e-5 and min(allowed) > 7.7e-4, "X unrestricted couplings")
    print(f"T3 (X) unrestricted fit, largest forbidden and smallest allowed: "
          f"{max(forbidden):.5g}, {min(allowed):.5g}")

    ratios = {r["edge"]: r["g"] for r in read_json("X/boundary_ratios.json")["selected"]}
    require({k: round(v, 6) for k, v in ratios.items()} ==
            {"BE": 1.879386, "DP": 1.879384}, "X free boundary ratios")

    held = [r for r in rows("lattice/X/xline_h6_late") if int(r["light"]) <= 1]
    forbidden, allowed = ([float(r["absC"]) for r in held if r["allowed"] == label]
                          for label in ("0", "1"))
    auc = sum((a > b) + .5 * (a == b) for a in allowed for b in forbidden) / (
        len(allowed) * len(forbidden))
    require(len(held) == 300 and round(100 * auc) == 85, "X held-out lattice responses")
    print(f"T3 (X) lattice held-out triples: {len(held)}, pairwise ranking score {auc:.2%}")

    parent = [r for r in rows("T/working_cubics") if r["side"] == "parent"]
    require(len(parent) == 455, "T unrestricted fit")
    indices = [tuple(int(r[k]) for k in "ijk") for r in parent]
    weights = [float(r["C"]) ** 2 for r in parent]
    masks = [(1 << (i - 1)) ^ (1 << (j - 1)) ^ (1 << (k - 1)) for i, j, k in indices]
    total = sum(weights)
    scores = []
    for assignment in range(1, 1 << 13):
        suppressed = [w for w, mask in zip(weights, masks)
                      if bin(assignment & mask).count("1") % 2]
        scores.append((sum(suppressed), assignment, len(suppressed)))
    (best, mask, count), (runner_up, _, _) = sorted(scores)[:2]
    odd = tuple(i for i in range(1, 14) if mask & (1 << (i - 1)))
    best, runner_up = math.sqrt(best / total), math.sqrt(runner_up / total)
    require(odd == (2, 4, 7, 10, 13) and count == 215 and
            math.isclose(best, 1.5364e-7, rel_tol=.0001) and round(runner_up, 2) == .28,
            "T unrestricted sign scan")
    print(f"T5 (T) unrestricted fit, {count} forbidden: {best:.5g} relative norm "
          f"(next assignment {runner_up:.5g})")

    common = [r for r in rows("T/invariant_OPE_comparison") if int(r["parent_j"]) > 3]
    relative = math.sqrt(sum((float(r["C_parent"]) - float(r["C_orb_aligned"])) ** 2
                             for r in common) / sum(float(r["C_parent"]) ** 2 for r in common))
    require(len(common) == 98 and math.isclose(relative, 6.905e-5, rel_tol=.002),
            "T common couplings outside sign alignment")
    print(f"T5 (T) and T4 (T_gauged), {len(common)} triples outside sign alignment: {relative:.5g}")


def table_checks():
    lattice = rows("lattice_comparison")
    for record in rows("lattice_summary"):
        theory = record["theory"]
        pairs = [r for r in lattice if r["theory"] == theory]
        differences = [float(r["lattice"]) - float(r["Delta_work"]) for r in pairs]
        rms = math.sqrt(math.fsum(d ** 2 for d in differences) / len(pairs))
        require(len(pairs) == int(record["N"]) and
                math.isclose(rms, float(record["RMS_difference"]), rel_tol=1e-10),
                f"{theory} lattice comparison")
        print(f"{theory} lattice dimension RMS: {rms:.7g}")

    windows = rows("search/windows")[:6]
    for r, count in zip(windows, (32, 31, 29, 19, 15, 12)):
        batches = {token.split("-")[1] for token in r["members"].split()}
        votes = [token.split("-")[1] for token in r["votes"].split()]
        require(len(batches) == count == int(r["blocks"]) and set(votes) == batches and
                len(votes) == count and len(r["members"].split()) == int(r["fits"]),
                f"Search charge window {r['rank']}")
    require(len(windows) == 6, "Search charge windows")
    print("Repeat search, counts by ranked window: " + ", ".join(r["blocks"] for r in windows))


if __name__ == "__main__":
    table_checks()
    modular_checks()
    c117_checks()
    symmetry_checks()
