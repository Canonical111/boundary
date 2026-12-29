"""Reproduce the disk comparisons with Python's standard library."""
import csv
import math
import statistics
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"


def rows(filename):
    with (DATA / filename).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def compare(name, records, reference, discrepancy, count):
    # Each unordered triple carries unit weight, including symmetry-suppressed entries.
    pairs = {}
    for r in records:
        key = tuple(int(r[col]) for col in "ijk")
        if key in pairs or tuple(sorted(key)) != key:
            raise ValueError(f"{name} duplicate or out of order triple {key}")
        disk, ref = float(r["disk"]), float(r[reference])
        delta = abs(disk - ref)
        if not math.isclose(delta, float(r[discrepancy]), rel_tol=1e-12, abs_tol=1e-15):
            raise ValueError(f"{name} inconsistent saved difference for {key}")
        pairs[key] = disk, ref, delta
    if len(pairs) != count:
        raise ValueError(f"{name} expected {count} triples")
    print(f"\n{name} (reference column {reference})")
    print("sample                   count     median |ΔC|     relative L2")
    for label, sample in [
        ("all", list(pairs.values())),
        ("at least two ranks ≤ 5", [v for k, v in pairs.items() if k[1] <= 5]),
        ("all three ranks > 5", [v for k, v in pairs.items() if k[0] > 5]),
    ]:
        norm = math.sqrt(math.fsum(v[2] ** 2 for v in sample) / math.fsum(v[1] ** 2 for v in sample))
        median = statistics.median(v[2] for v in sample)
        print(f"{label:<24} {len(sample):4} {median:16.8g} {norm:15.8g}")
    print("largest |ΔC|                 disk       reference            |ΔC|")
    for key in sorted(pairs, key=lambda k: -pairs[k][2])[:3]:
        disk, ref, delta = pairs[key]
        print(f"{str(key):<17} {disk:15.10f} {ref:15.10f} {delta:15.10f}")


def variants(records):
    """Compare the stored columns as supplied, with no rephasing or outlier removal."""
    print("\nT2 (C148) raw disk variants versus sphere")
    print("variant     opposite signs   median |ΔC|   max |ΔC|   ranks at maximum")
    for column in [f"option{i}" for i in range(8)]:
        entries = [(float(r[column]), float(r["sphere"]), tuple(int(r[k]) for k in "ijk"))
                   for r in records]
        if not all(math.isfinite(a) and math.isfinite(b) for a, b, _ in entries):
            raise ValueError(f"Non-finite data in {column}")
        errors = [(abs(a - b), ranks) for a, b, ranks in entries]
        flips = sum(a * b < 0 for a, b, _ in entries)
        median = statistics.median(delta for delta, _ in errors)
        peak, ranks = max(errors)
        print(f"{column:<10} {flips:15} {median:14.7g} {peak:11.7g}   {ranks}")


def main():
    # Use the common phase convention supplied for the reference disk inversion.
    arc = rows("C148/arc455.csv")
    if any(r["disk"] != r["option0"] for r in arc):
        raise ValueError("The reference disk fit differs from option0")
    compare("T2 (C148)", arc, "sphere", "absolute_error", 455)
    variants(arc)
    joint = rows("T/working_cubics.csv")
    for side, key, n in [("orb", "T4 (T_gauged)", 680), ("parent", "T5 (T)", 455)]:
        compare(key, [r for r in joint if r["side"] == side], "C", "abs_disk_difference", n)


if __name__ == "__main__":
    main()
