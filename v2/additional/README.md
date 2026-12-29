# Two further candidates near c = 1.25710655

These spectra lie outside the [seventeen theories in the Letter](../data/catalogue.csv). The search recovered the charge of an earlier lattice-guided lead from a boundary crossing calculation. The proposed order-two symmetry entered the ansatz. The second spectrum comes from the twisted sectors of the same calculation. They share input data and provide limited independent evidence for each other.

| Candidate | First scalar Δ | Second scalar Δ | Proposed relation | Estimated count below 2 |
|---|---:|---:|---|---:|
| P116 | 0.087247 | 0.098501 | Parent | 22 |
| P116hat | 0.058727 | 0.098501 | ℤ₂ orbifold | 24 |

The [catalogue entries](candidates.csv) give the stored central values. Counts include multiplicity and both signs of spin. The shared invariant sector contributes twelve states. Ten odd states enter the parent and twelve integer-spin twisted states enter the proposed orbifold.

## What repeated

The [order comparison](orders.csv) uses three boundary truncations and two angular truncations. The central charge at line orders 18 and 20 agrees to about four parts in a billion. The gauged gap changes by about 0.000002. The order-18 modular S residuals through dimension 5.75 were approximately 0.000020 and 0.000032 for the parent and gauged spectra. The order comparisons share a starting solution.

[Conditional modular counts](modular.csv) summarize two sets of assumptions per spectrum. Assume a compact unitary bosonic theory with a unique vacuum, integer spins and modular invariance. Each required primary up to the specified prefix occupies a separate signed-spin interval. The columns `low`, `high` and `dc` give radii in millionths for dimensions below two, higher dimensions and the shared central charge. All additional primaries have dimension at least `lower_assumption`. The available contribution `upper` is smaller than `cost` for one extra primary through two. This tests for missing states conditional on the stipulated intervals. The archive contains the summary bounds only. It does not provide the full set of functionals or interval witnesses for this pair.

## Why the lattice evidence is mixed

The [projected loop TNR comparison](lattice-projected.csv) used earlier order-16 forecasts. The first five scalar levels were used in selecting the model. The eleven additional levels comprise scalar ranks 6–8 and eight positive spin-one levels including descendants. At bond dimension 36 their mean absolute errors were 0.001655 for P116 and 0.000553 for P116hat. Each projected result uses three late measurements.

The [fixed-weight tests](lattice-fixed.csv) drifted far from both targets. At bond dimension 28 the microscopic interaction was held fixed after tuning step 16. At the two subsequent steps the estimated c fell from 0.186 to 0.050 for P116 and from 0.648 to 0.394 for P116hat. These runs failed to establish a stable critical lattice realization. A second independent boundary reconstruction would give a stronger test of the proposed bulk spectra.

The two fitted scalar entries and order comparisons, modular summaries and lattice readouts are the available records here. These are provisional candidates. No complete spectrum or bulk OPE tensor is claimed.
