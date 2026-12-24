"""Verify the C117 current-exclusion witnesses over saved block intervals."""

import csv
from fractions import Fraction
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / "data" / "C117"
SPINS = (18, 20, 22, 23, 24)


def rows(name):
    with (DATA / f"{name}.csv").open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def linear_interval(coefficients, intervals):
    endpoints = [sorted((c * lo, c * hi)) for c, (lo, hi) in zip(coefficients, intervals)]
    return sum(lo for lo, _ in endpoints), sum(hi for _, hi in endpoints)


def verify():
    separation = rows("hol1_separation")
    require({int(row["J"]) for row in separation} == set(range(12)) and
            all(Fraction(row["distance"]) > 0 for row in separation),
            "Saved right-weight separation")
    earlier = rows("hol1")
    require({int(r["J"]) for r in earlier} == {18, 20} and
            all(Fraction(r["A_min"]) > Fraction(r["A_max"]) > 0 for r in earlier),
            "Spin 18 and 20 amplitude contradictions")

    intervals = {}
    for row in rows("hm1_data"):
        key = tuple(int(row[n]) for n in ("J", "order", "n"))
        lo, hi = Fraction(row["lo"]), Fraction(row["hi"])
        require(lo <= hi and key not in intervals, f"Block interval {key}")
        intervals[key] = lo, hi

    cases = rows("hm1")
    require(len(cases) == 10 and {(int(r["J"]), int(r["g"])) for r in cases} ==
            {(j, g) for j in SPINS for g in (-1, 1)}, "Current and charge case coverage")
    for row in cases:
        spin, charge = int(row["J"]), int(row["g"])
        orders = list(map(int, row["orders"].split()))
        coefficients = list(map(int, row["coefficients"].split()))
        require(len(orders) == len(coefficients), "Witness coefficient count")
        _, cost = linear_interval(coefficients, [intervals[spin, r, -1] for r in orders])
        require(cost == Fraction(row["cost"]) < 0 and row["excluded"] == "True",
                f"Vacuum cost for spin {spin}, charge {charge}")
        allowed = list(range(12, max(orders) + 1))
        if spin % 2 == 0 and charge == 1:
            allowed.insert(0, 0)
        for n in allowed:
            margin, _ = linear_interval(coefficients, [intervals[spin, r, n] for r in orders])
            require(margin >= 0, f"Block at n={n}, spin {spin}, charge {charge}")
        print(f"Spin {spin}, charge {charge:+}: negative vacuum bound, nonnegative exchange bounds.")


if __name__ == "__main__":
    verify()
