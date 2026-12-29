# Boundary spectra and changing fields

A strip has a boundary condition at each end. With the same end $a$ on both sides the strip describes operators living on that boundary. With distinct ends $a,b$ it describes operators changing one boundary condition into the other. The lowest $ab$ weight need not be zero. A low weight in this channel does not by itself indicate an instability of either boundary.

## Catalogue of annuli

The [boundary catalogue](boundaries.csv) gives one row per elementary candidate. In [annuli.csv](annuli.csv) each of the 17,834 unordered pairs within T1–T5 appears once, including all 384 self strips. Look up both endpoints using `theory` with `first` or `second` as the boundary label. Check both orders when searching for a mixed pair.

* `vac` is 1 on a self strip and 0 on a changing strip. `gap` is the first positive weight, excluding the self vacuum. `nrel` counts positive weights strictly below one, including repetitions.
* `peak` and `probe` record reduced trace discrepancies over the fitted interval and at nearby probe points, respectively. Columns ending in `_alt` use the alternative fit. Their spread measures sensitivity to the fit.
* In T3, `line` lists the channels contributing to the strip. `XX` is the identity line and `XL`, `XM`, `XN` are the three nontrivial lines. Multiple entries indicate a direct sum.
* The [boundary OPE index](boundary_ope_index.csv) identifies the two self strips used for the [matrix elements in Appendix A](prl-v2/boundary-ope.csv). These are T1 `A01_0` and T2 `A`. The matrix elements use the four lightest nontrivial boundary probes on each strip.

For example, T1 `A01+` to `A01_0` has ground weight about 0.556235. In the [original C117 notation](prl-v2/T1-boundary-labels.csv) those ends are B+ and A. In an ordered vertex, keep the indicated orientation.

## Earlier strip fits

The [original summary](legacy/boundaries.csv) lists individual ends and some symmetry representatives. The tables below retain the original labels and supply selected levels and ordered vertices. Coverage varies by fit. Missing couplings and levels are unknown.

| Theory | Strip levels | Further data |
|---|---|---|
| T1 (C117) | [Joint self and changing spectra](C117/strips.csv), [changing fields with explicit image labels](C117/changing_levels.csv) | [Vacuum overlaps](C117/g_factors.csv), [one-points](C117/one_points.csv), [bulk-to-boundary coefficients](C117/bulk_boundary.csv), [selected ordered AB₊ vertices](C117/changing_vertices.csv) |
| T2 (C148) | [A through E](C148/gx232_edges.csv), [G, H and J](C148/parity_levels.csv), [changing levels](C148/changing_levels.csv) | [Ordered vertices](C148/changing_vertices.csv), [G, H and J parity vertices](C148/parity_opes.csv), [one-points](C148/one_points.csv) |
| T3 (X) | [Self and changing levels](X/exact_open.csv) | [Vertices](X/exact_network.csv), [line images](X/exact_open_boundaries.csv) |
| T4 and T5 | [Self and changing levels on both sides](T/strips.csv) | [Triangle comparisons](T/main_transfer.csv), [parent cyclic vertices](T/xupgplus_levels.csv), [orbifold cyclic vertices](T/xuogfloor2_levels.csv), [tests on omitted words](T/holdout_summary.csv), [bulk-to-boundary coefficients](T/bulk_boundary.csv) |

## Reading the indices

* **T1 (C117).** The joint fit is `tylink3`. A self strip starts at its first nonidentity primary. Use the separate `sector` column in the changing-level table for explicit ± labels. Its `source` field records the original fit label. The first A to B₊ weight is about 0.556235. In the selected AB₊ vertices, `aa_probe` labels the A self insertion, `ab_slot` labels the changing ket and the changing bra is the ground field. The independent fixed-A inputs come from three- and four-probe fits. Read `real` and `imag` together in the fit's phase convention. The earlier fit marked the third and fourth [triples](../docs/results.md) as tentative.
* **T2 (C148).** In `changing_levels.csv` the index zero is the changing ground field. For example, CH_0 has weight about 0.072768. Join the `field` label to `field1`, `field2` and `field3` of the vertex table. The coefficient `T` uses unit metric on the undivided disk. Converting the normalization for a self field on $a$ introduces a factor $\sqrt{g_a}$. Keep the ordering and phase conventions when comparing entries. The columns for alternative fits describe sensitivity to the truncation.
* **T3 (X).** Use `h_common` for tied levels. For example, `AA.1 AB.0 AB.0` gives the strip and slot for each insertion. The vertex columns `real` and `imag` specify a complex coefficient. The filenames beginning with `exact` refer to imposed line relations.
* **T4 and T5.** Use `sector` together with `edge`. The label `parent` denotes T5 (`T`) and `orbifold` denotes T4 (`T_gauged`). In the triangle table the latter is abbreviated to `orb`. The first weight `h1` is the first nonidentity primary on a self strip or the ground primary on a changing strip. The triangle table compares magnitudes and ratios for selected triples. The cyclic-fit tables give `re` and `im` for two opposite-changing insertions and one self insertion, indexed by `edge`, `m` and intermediate boundary `via`. They use fixed input weights and separately fitted amplitudes, with $g_A=1$ for the parent and $g_Q=1$ for the orbifold. Orientation reversal conjugates the coefficient. It is not a complete signed tensor. See [gauging checks](T/README.md) for the limitations of these reconstructions.

Boundary vertices carry the ordering of the insertions and the intermediate strip labels. Sorting their indices as for three bulk scalars would generally lose information.
