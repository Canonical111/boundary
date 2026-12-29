# How well do disk couplings agree with the bulk fit?

For T2 (C148), the eight-boundary reconstruction and the sphere fit use the same dimensions. Once the field signs are aligned, **all 455 reference signs agree**, yet the largest absolute difference is **0.09283**. It occurs for the self-coupling of scalar 13, the perturbing field in the proposed flow to the five-state parafermion orbifold. The median absolute difference over all triples is only 0.00006366, so the median gives a poor indication of the discrepancy in this particular coupling.

For T5 (`T`) and its proposed orbifold T4 (`T_gauged`), the available reference is the joint fit. It incorporates disk data. The comparisons below measure consistency within each theory. They answer a different question from the [agreement between the two theories under gauging](../data/T/README.md).

## Largest absolute differences

Ranks are local to each theory. The C148 values come from the `disk` and `sphere` columns of [arc455.csv](../data/C148/arc455.csv) in their common sign convention. For T4 and T5 the columns are `disk` and `C` of [working_cubics.csv](../data/T/working_cubics.csv). The table shows the three largest discrepancies per theory.

| Theory | Ranks $(i,j,k)$ | Disk | Reference | Absolute difference |
|---|---|---:|---:|---:|
| T2 | (13, 13, 13) | 1.549018 | 1.456192 | 0.092827 |
| T2 | (11, 11, 13) | 0.328015 | 0.292936 | 0.035079 |
| T2 | (8, 8, 13) | 0.232295 | 0.245850 | 0.013555 |
| T4 | (13, 15, 15) | 0.410459 | 0.639726 | 0.229267 |
| T4 | (14, 15, 15) | 1.198674 | 1.406225 | 0.207551 |
| T4 | (14, 14, 14) | 0.922108 | 0.745308 | 0.176801 |
| T5 | (12, 12, 12) | 0.865523 | 0.745477 | 0.120046 |
| T5 | (11, 12, 12) | 0.729209 | 0.638829 | 0.090380 |
| T5 | (12, 13, 13) | −0.916134 | −0.842183 | 0.073951 |

The release has no equivalent paired disk and sphere tensors for T1 (C117) or T3 (X).

## Dependence on the external fields

Each unordered triple contributes once. The median uses absolute differences. Each relative discrepancy is the Euclidean norm of the vector of differences divided by the norm of the reference vector on the same subset. This avoids dividing individual entries by values close to zero.

| Theory | Triples | Median absolute difference | Relative discrepancy, all | At least two ranks ≤ 5 | All three ranks > 5 |
|---|---:|---:|---:|---:|---:|
| T2 | 455 | 6.37 × 10⁻⁵ | 1.74% | 0.0116% | 3.63% |
| T4 | 680 | 1.20 × 10⁻⁵ | 5.64% | 0.0697% | 12.51% |
| T5 | 455 | 1.50 × 10⁻⁴ | 4.09% | 0.0357% | 8.84% |

Triples with exactly one rank at or below five enter the full sample only. The end columns isolate two subsets to show how the agreement changes as the probes become heavier.

## Sensitivity to the T2 disk extraction

The reference column `disk` equals `option0` for every triple. The table below compares every stored alternative with the same `sphere` column. It counts opposite signs directly from the stored values, without further sign changes, thresholding or outlier removal.

| Disk column | Opposite signs out of 455 | Median absolute difference | Largest absolute difference | Ranks at maximum |
|---|---:|---:|---:|---|
| `option0` | 0 | 0.00006366 | 0.09283 | (13, 13, 13) |
| `option1` | 5 | 0.00035303 | 0.10555 | (8, 13, 13) |
| `option2` | 110 | 0.08596650 | 11.75075 | (5, 11, 11) |
| `option3` | 1 | 0.00008261 | 0.03683 | (8, 8, 13) |
| `option4` | 0 | 0.00001790 | 0.02814 | (13, 13, 13) |
| `option5` | 0 | 0.00012222 | 0.06643 | (13, 13, 13) |
| `option6` | 0 | 0.00004935 | 0.11824 | (13, 13, 13) |
| `option7` | 1 | 0.00006889 | 0.10764 | (13, 13, 13) |

The largest discrepancy occurs for $C_{5,11,11}$ in `option2`, which uses only boundaries G, H and J. It gives −11.80399 against −0.05324 on the sphere. For the same triple the eight-boundary reference disk value is −0.05448. The five-boundary extraction using A through E has five sign mismatches. Combining all eight boundaries in the reference setting removes the mismatches. These settings reuse data, so the spread cannot serve as a statistical error bar.

The [reconstruction script](../examples/c148/replay_disk.py) specifies the inputs below. The columns count resolved closed-channel slots, give the open-channel cutoff on A through E where present, and set the regularization and minimum modulus. The open cutoff on G, H and J is 5.22 throughout.

| Option | Boundaries | Closed slots | Open cutoff on A–E | Regularization | Minimum modulus |
|---|---|---:|---:|---:|---:|
| 0 | All eight | 16 | 9.4 | 10⁻⁶ | 3.5 |
| 1 | A, B, C, D, E | 16 | 9.4 | 10⁻⁶ | 3.5 |
| 2 | G, H, J | 16 | N/A | 10⁻⁶ | 3.5 |
| 3 | All eight | 18 | 10.4 | 10⁻⁶ | 3.5 |
| 4 | All eight | 20 | 10.4 | 10⁻⁷ | 3.5 |
| 5 | All eight | 16 | 9.4 | 10⁻⁵ | 3.5 |
| 6 | All eight | 16 | 9.4 | 10⁻⁷ | 3.5 |
| 7 | All eight | 16 | 9.4 | 10⁻⁶ | 4.0 |

Running `python3 examples/c148/replay_disk.py --all` with the [example dependencies](../examples/README.md) reproduces the archived disk coefficients across all eight settings to a maximum absolute difference of 2.15 × 10⁻⁹ in our test. This measures agreement with the saved disk computation, including the G, H and J subset. The larger differences above compare the disk result with a separate sphere fit.

## Reproduce the comparisons

Run [the comparison script](../tools/compare_ope.py) from the repository root with Python 3.10 or later. It reads the two CSV files, checks the stored absolute differences, then prints the worst triples, subset norms and variant comparisons. There is no optimization step.

```sh
python3 tools/compare_ope.py
```

[Results](results.md) · [Evidence for the paper’s claims](evidence.md) · [Table conventions](../data/README.md)
