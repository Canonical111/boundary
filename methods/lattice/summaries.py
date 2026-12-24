"""Reduce completed runs to the estimates used in the paper's scalar comparison."""

import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]


def archive(path):
    with np.load(path, allow_pickle=False) as data:
        return dict(data)


def fan():
    from ordinary import NAMES, compare_estimates, endpoint

    charges, estimates = [], []
    for tag in ("proj40", "proj48"):
        direct = archive(Path("runs", f"{tag}.npz"))
        delayed = archive(Path("runs", f"X_{tag}.npz"))
        geometry = archive(Path("runs", f"shapes_{tag}.npz"))
        if direct["n"][-1] != 32 or not set(range(10, 33)).issubset(delayed["n"]):
            raise ValueError(f"original extrapolation windows require the full {tag} run and delayed readouts")
        raw = compare_estimates(direct, 0.41, 12)[0]
        improved = compare_estimates(endpoint(direct, delayed), 0.41, 12)[0]
        charges.extend([raw[0], improved[0], geometry["comb"].mean(), geometry["c45"].mean()])
        estimates.append(improved[1:])
    fields = zip(NAMES, np.mean(estimates, axis=0), strict=True)
    response = Path("results", "proj48_response_32.npz")
    if response.exists():
        fan_signs(response)
    return np.median(charges), sorted(fields, key=lambda row: row[1])


def fan_signs(path):
    from operator_frame import RATIO, matrices, measure

    trajectory = archive(Path("runs", "proj48.npz"))
    response = {key: value[None] for key, value in archive(path).items()}
    smear = measure(trajectory, response, 31, 0)["b"]
    even, odd, _ = matrices(response, 0, smear, RATIO)
    even = np.einsum("iik->ik", even[1:, 1:])
    odd = np.einsum("iik->ik", odd)
    diagonal = {f"E{i}": values for i, values in enumerate(even, 1)}
    diagonal.update({f"O{i}": values for i, values in enumerate(odd, 1)})
    reference = ROOT / "data/lattice/C117/relative_signs.csv"
    with reference.open(newline="", encoding="utf-8") as source:
        signs = [row for row in csv.DictReader(source) if row["tag"] == "final"]
    total, matching = 0, 0
    output = Path("results", "C117_relative_signs.csv")
    with output.open("w", encoding="utf-8", newline="") as destination:
        writer = csv.writer(destination)
        writer.writerow(["insertion", "state", "lattice_sign", "early_bootstrap_sign"])
        for row in signs:
            index = int(row["field"][1:]) - 1
            anchor = odd[0, index]
            for state, bootstrap in zip(row["states"].split(), row["early_bootstrap_signs"], strict=True):
                value = np.sign(diagonal[state][index] * anchor)
                measured = {-1.0: "-", 0.0: "0", 1.0: "+"}[value]
                writer.writerow([row["field"], state, measured, bootstrap])
                total += 1
                matching += measured == bootstrap
    print(f"C117 relative signs matching early bootstrap: {matching}/{total}")


def asymmetric():
    charges, estimates = [], []
    for tag in ("h9", "b9"):
        trajectory = archive(Path("runs", f"{tag}.npz"))
        measurements, highest, scalars = [], {}, []
        for path in sorted(Path("runs", tag).glob("m*_*.npz")):
            step, rank, _ = map(int, path.stem[1:].split("_"))
            if step >= 11:
                measurements.append((step, rank, archive(path)))
        if len(measurements) < 2:
            raise ValueError(f"missing late tilted measurements for {tag}")
        for step, rank, data in measurements:
            if step not in highest or rank > highest[step][0]:
                highest[step] = rank, data["comb"]
            levels = data["E"][data["sE"] == 0]
            if len(levels) >= 13:
                scalars.append(levels[:13])
        charges.extend([np.nanmedian(trajectory["c"][trajectory["n"] >= 11]),
                        np.median([value for _, value in highest.values()])])
        estimates.append(np.median(scalars, axis=0))
    return np.mean(charges), [("", value) for value in np.mean(estimates, axis=0)]


def line_sectors():
    from xline import FROZEN, NL, extract, fmt, fusion, infer, reps, statistics

    readout = archive(Path("runs", "xhard28", "m20_156_46.npz"))
    steps, _, amplitudes, _ = extract("h6")
    late = amplitudes[steps >= 11]
    inferred, _, _ = infer(late)
    keep = NL <= 1
    heldout = statistics(reps(late, keep), fusion(FROZEN)[keep])
    print(f"h6 sector assignment {fmt(inferred)}")
    print(f"h6 held-out AUC for {keep.sum()} triples is {heldout['auc']:.6f}")
    fields = zip(fmt(FROZEN), readout["E"][readout["sE"] == 0][:13], strict=True)
    return readout["c"].item(), list(fields)


def graph2():
    from g2data import records
    from g2summary import stats

    stats(records())
    result = {}
    for key, sector in (("T", "periodic"), ("T_gauged", "gauged")):
        with Path("results", f"g2{sector}.csv").open(newline="", encoding="utf-8") as source:
            result[key] = [(row["sector"], float(row["median"])) for row in csv.DictReader(source)
                           if float(row["abs_spin"]) == 0 and float(row["median"]) < 2]
    return result


def export(theory, fields):
    target = Path("results", f"scalars_{theory}.csv")
    with target.open("w", encoding="utf-8", newline="") as destination:
        writer = csv.writer(destination)
        writer.writerow(["rank", "sector_or_level", "Delta"])
        writer.writerows((rank, label, value) for rank, (label, value) in enumerate(fields, 1))
    print(f"Saved {len(fields)} scalar estimates to {target}")


def run(theory):
    if theory == "T":
        for key, fields in graph2().items():
            export(key, fields)
        return
    methods = {"C117": fan, "C148": asymmetric, "X": line_sectors}
    central_charge, fields = methods[theory]()
    print(f"{theory} lattice central charge {central_charge:.8f}")
    export(theory, fields)
