"""Reconstruct the C148 scalar OPE from the saved two-bulk disk blocks."""

import argparse
from collections import defaultdict
import csv
from pathlib import Path

import numpy as np
from scipy import linalg

HERE = Path(__file__).resolve().parent
SITES = "ABCDEGHJ"
# Sites, closed slots, open cutoff on A–E, regularization, minimum modulus.
SETTINGS = [
    (SITES, 16, 9.4, 1e-6, 3.5),
    ("ABCDE", 16, 9.4, 1e-6, 3.5),
    ("GHJ", 16, 9.4, 1e-6, 3.5),
    (SITES, 18, 10.4, 1e-6, 3.5),
    (SITES, 20, 10.4, 1e-7, 3.5),
    (SITES, 16, 9.4, 1e-5, 3.5),
    (SITES, 16, 9.4, 1e-7, 3.5),
    (SITES, 16, 9.4, 1e-6, 4.0),
]


def project(matrix, tail, rho):
    vectors, values, _ = linalg.svd(tail, full_matrices=False)
    suppression = 1 - rho / np.hypot(values, rho)
    return matrix - vectors @ ((vectors.T @ matrix) * suppression[:, None])


def least_squares(matrix, target, rho, scales):
    left, values, right = linalg.svd(matrix * scales, full_matrices=False)
    weights = values / (values ** 2 + rho ** 2)
    return scales * (right.T @ (weights * (left.T @ target)))


def reconstruct(blocks, settings):
    sites, slots, cutoff, rho, modulus_minimum = settings
    dims, weights, overlap = blocks["D"], blocks["H"], blocks["X"]
    open_tail = blocks["V"]
    closed_dims = np.r_[dims, blocks["U"]]
    modulus = blocks["s"] >= modulus_minimum
    label_positions = [blocks["labels"].item().index(site) for site in sites]
    cutoffs = np.array([cutoff] * 5 + [5.22] * 3)
    heavy_closed = closed_dims >= closed_dims[slots] - 1e-9

    pair_coefficients = []
    inverse_norms = []
    for index, (i, j) in enumerate(blocks["pairs"]):
        power = dims[i] + dims[j] - .5
        closed = blocks["Z"][index][modulus]
        opened = blocks["O"][index][:, modulus]
        vacuum = blocks["I"][index][modulus]
        projected = []
        for position in label_positions:
            keep = weights[position] <= cutoffs[position]
            products = overlap[i, position, keep] * overlap[j, position, keep]
            open_sum = opened[position][:, keep] @ products
            closed_light = closed[:, :slots] * overlap[:slots, position, 0]
            system = np.column_stack([open_sum, vacuum, closed_light])
            heavy_open = open_tail >= cutoffs[position] - .2
            open_columns = blocks["W"][index][modulus][:, heavy_open] * (
                1 + open_tail[heavy_open]) ** power
            closed_columns = closed[:, heavy_closed] * (1 + closed_dims[heavy_closed]) ** power
            projected.append(project(system, np.column_stack([open_columns, closed_columns]), rho))

        matrix = np.vstack(projected)
        scales = (1 + dims[:slots]) ** power
        if i == j:
            # The disk identity fixes the absolute two-point normalization.
            solution = least_squares(matrix[:, 1:], matrix[:, 0], rho * .2, np.r_[1., scales])
            inverse_norms.append(solution[0])
        else:
            solution = least_squares(matrix[:, 2:], matrix[:, 0], rho * .2, scales)
        pair_coefficients.append((i, j, solution[-slots:]))

    inverse_norms = np.asarray(inverse_norms)
    normalization = np.sign(inverse_norms) / np.sqrt(abs(inverse_norms))
    grouped = defaultdict(list)
    for i, j, coefficients in pair_coefficients:
        for k, coefficient in enumerate(coefficients[:13]):
            triple = tuple(sorted((i + 1, j + 1, k + 1)))
            value = coefficient * 4. ** -dims[k] * normalization[i] * normalization[j] / normalization[k]
            grouped[triple].append(value)
    return {triple: np.median(values) for triple, values in grouped.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="evaluate all eight saved settings")
    args = parser.parse_args()
    with np.load(HERE / "disk_blocks.npz", allow_pickle=False) as stream:
        blocks = dict(stream)
    table = HERE.parents[1] / "data" / "C148" / "arc455.csv"
    with table.open(encoding="utf-8-sig", newline="") as stream:
        reference = {tuple(int(r[k]) for k in "ijk"): r for r in csv.DictReader(stream)}
    for index, settings in enumerate(SETTINGS if args.all else SETTINGS[:1]):
        results = reconstruct(blocks, settings)
        if set(reference) != set(results):
            raise ValueError(f"Setting {index} reconstructed the wrong scalar triples")
        error = max(abs(value - float(reference[triple][f"option{index}"]))
                    for triple, value in results.items())
        if error > 2e-6 or not np.isfinite(list(results.values())).all():
            raise ValueError(f"Setting {index} differs from the saved disk results by {error:.6g}")
        sphere = {triple: float(r["sphere"]) for triple, r in reference.items()}
        signs = sum(results[t] * sphere[t] > 0 for t in results)
        median = np.median([abs(results[t] - sphere[t]) for t in results])
        print(f"Setting {index}, disks {settings[0]}: {signs}/455 sphere signs, "
              f"median absolute difference {median:.5g}, disk replay max error {error:.4g}")


if __name__ == "__main__":
    main()
