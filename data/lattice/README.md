# Lattice measurements

The [replay guide](../../methods/lattice/README.md) explains the finite-size transfer matrices, tensor network renormalization (TNR) runs and the reduction of archived measurements to the manuscript tables. The [combined comparison](../lattice_comparison.csv) aligns one entry per scalar rank with the working bootstrap dimensions. Its differences are lattice minus bootstrap. Use `theory` and `i` for the T1–T5 ranks in Table II. `companion_key` identifies the archived measurement series.

For the five additional models in Table S2 (T6, T9, T10, T14 and T16), use the [weights](../prl-v2/lattice-models.csv), [ordered levels](../prl-v2/lattice-levels.csv) and [comparisons](../prl-v2/lattice-comparisons.csv). Those tables give the tests at bond dimensions 28, 32 and 36.

[Seed matrices](seeds.csv) store the upper triangle of a symmetric nearest-neighbor weight matrix, normalized to $W_{00}=1$. These are starting couplings. The representative hard fan is `proj48`, with hub 0 and path 3–1–2–4. The extra vertex 5 attaches to 3 in `h9` and `b9`, to 1 in `xhard28`, and to 0 in `graph2`. For the last graph the gauged reflection is $(1\,2)(3\,4)$. The perturbed `near28` model has all bonds present. The reported long-distance estimates use scale-dependent tuning.

| Theory | Archived measurements |
|---|---|
| T1 (C117) | [Scalar dimensions](C117/scalars.csv), [central charge](C117/central.csv) and [sensitivity](C117/central_sensitivity.csv), [transfer levels](C117/levels.csv), [diagonal magnitudes](C117/diagonal_magnitudes.csv), [relative signs](C117/relative_signs.csv), [crossover](C117/crossover.csv). In the crossover, `O1` is the lightest periodic odd level and `T1` denotes the lightest projected twisted level. This column name labels a level within the T1 theory. |
| T2 (C148) | [Starting weights in the run convention](C148/weights.csv), [central charges](C148/central.csv), [spectra](C148/spectrum.csv). The bootstrap estimate of the charge was used in branch selection. |
| T3 (X) | [Spin-resolved levels](X/xtilted.csv), [assignments and held-out comparisons](X/xline_summary.csv), [label training table](X/xline_train.csv), [late h6 contractions](X/xline_h6_late.csv). The 300 triples with `light <= 1` are outside the label assignment. Rank by `absC`, giving a tie half weight. |
| T4 (`T_gauged`) and T5 (`T`) | [Graph-2 spectrum](T/g2compare_levels.csv), [scalar measurements](T/g2compare_scalars.csv) and [run summary](T/g2summary.csv). The torus sectors share invariant levels, so they have correlated errors. |

A lattice run ID selects a set of algorithm parameters in addition to the microscopic weights. The replay guide identifies which run and readout windows enter each quoted result.
