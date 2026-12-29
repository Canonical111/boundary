# What the numerical record supports

The [reproduction guide](reproduce.md) maps the results in the paper to the supplied tables and programs. This page distinguishes a missing table, an archived result that depends on earlier calculations, and a result a reader can recompute directly. The [prompt history](history/execute-quantum-boundary-spaces.md) documents the discovery of T2 (C148). The numerical comparisons below use the archived inputs. See the [theory index](../data/theories.csv) for the calculation keys.

## Where the record stops

| Result | Available evidence | What is missing for an independent check |
|---|---|---|
| Boundary counts for T1–T5 | The [catalogue](../data/boundaries.csv) lists 384 candidates, with [17,834 annulus summaries](../data/annuli.csv) and [conditional cutoffs](../data/prl-v2/counts.csv). | The summaries alone cannot reproduce the fits or establish completeness. The tests for additional boundaries cover 78 candidates within five specified ranges. |
| Lattice estimate $c\simeq1.172$ for T5 (T) | The [starting weights](../data/lattice/seeds.csv), [TNR workflow](../methods/lattice/README.md) and [graph-2 spectrum](../data/lattice/T/g2summary.csv) identify the simulations. | A table of central-charge estimates by scale for `g2l24` and `g2l28`, with the readout used to quote 1.172. The tabulated levels alone do not determine the vacuum energy. |
| T1 (C117) annulus lower bound $g_b>0.3644395$ | The [annulus table](../data/C117/annulus_bounds.csv) gives the bound and its assumptions in `gdouble3`. | The functional coefficients and a replay of the positivity proof over the full allowed remainder. |
| T1 (C117) spin bounds and failure of the joint assignment at spins 13–15 | The [245-multiplet premise](../data/C117/spectral_hypothesis.json), [bands](../data/C117/bt105.csv), [twist intervals](../data/C117/gaps_final.csv) and [current checks](../examples/c117/README.md) are supplied. | The upstream modular interval construction and the joint contradiction for the trial assignment. The current checks use stored enclosures. The `trial_inside` flag concerns one interval at a time. |
| Repeat search over 32 batches of 4,096 starts | The [promotion ledger](../data/search/promoted_fits.csv), [ranked windows](../data/search/windows.csv) and [search code](../examples/search/README.md) allow the reported frequencies to be recounted. | The ledger starts after promotion. Reexamining every rejected start and optimizer path requires running the search again. |
| Sensitivity of the T5 to T4 gauging test | The [98-triple calculation](../data/T/README.md) and all [six summaries](../data/T/transfer_tests.csv) are supplied. | Full initialization, parameter constraints and individual fitted tensors for all alternative runs. The two `identified` controls impose equality. |
| Joint spectral fits and disk reconstruction | The [C148 disk replay](../examples/README.md) reconstructs 455 coefficients in eight settings using the saved Virasoro blocks. | The full block-bank generation and all joint-fit optimization histories. The code checks the reconstruction conditional on the archived blocks and fitted inputs. |

These limitations affect the extent of independent verification. They do not by themselves invalidate the estimates. None of the finite fits establishes the existence of a CFT.

## Checks that start from the published numerical inputs

From the repository root, `python3 tools/reproduce.py` checks the numerical comparisons below. See the [reproduction guide](reproduce.md) for separate commands that solve the disk systems, check positivity and repeat the boundary search.

| Comparison | Evidence and result |
|---|---|
| T1 (C117) torus prediction | The [frozen spectrum](../data/C117/disk_forecast.json) gives maximum relative modular discrepancy $8.023\times10^{-12}$ at the eight test moduli. |
| T2 (C148) spin replacement | The [frozen spectrum](../data/C148/torus_forecast.json) gives modular differences of about $-2.07\times10^{-11}$ and $0.002111$ before and after replacing the spin-one pair with two scalars at fixed dimension. |
| T1 (C117) self-duality | [Three probes](../data/C117/order_disorder_3probe.csv) and [four probes](../data/C117/order_disorder_4probe.csv) give maximum order-disorder differences of $1.6362\times10^{-10}$ and $2.7155\times10^{-8}$. Both use T1 boundary `A01_0` (archived A). |
| T1 (C117) couplings and overlaps | The [fit before imposing duality](../data/C117/neutral_before_duality.csv) gives a largest forbidden magnitude of $7.8658\times10^{-9}$ and a smallest allowed magnitude of 0.012554. [Ordinary boundary overlaps](../data/C117/g_factors_ordinary.csv) give ratios 1.41421353 and 1.41421360. The final fit already imposes the selection rules. |
| T1 (C117) close levels | [Combined symmetry labels](../data/C117/levels_below_6_536.csv) distinguish all 20 pairs with the same absolute spin and separation below 0.1. Two pairs, slots 2 and 3 and slots 37 and 39, have the same internal charge and opposite proposed duality signs. |
| T2 (C148) disk and sphere | [Eight-boundary reference](disk-comparisons.md) with 455 matching signs, median absolute difference $6.37\times10^{-5}$ and maximum 0.09283. See the separate [spin-six check](../examples/c148/positivity/README.md) for the excluded heavy exchange. |
| T3 (X) symmetry | The [unrestricted tensor](../data/X/unrestricted_scalar_ope.csv) has a largest forbidden magnitude of $6.84\times10^{-5}$ and a smallest allowed magnitude of $7.80\times10^{-4}$. The [free overlap ratios](../data/X/boundary_ratios.json) test the line action. |
| T3 (X) lattice sectors | The [original h6 contractions](../data/lattice/X/xline_h6_late.csv) give a pairwise ranking score (AUC) of 84.58% over 300 withheld responses, rounding to 85%. In the [run summary](../data/lattice/X/xline_summary.csv), select `late` and `held_all`. Runs `xhard24` and `xhard28` give 88.75% and 83.15%. The latter supplies the tabulated scalar dimensions. |
| T5 sign assignment and gauging | The [sign scan](../data/T/joint_sign_scan.csv) records 215 forbidden entries, with relative norm $1.54\times10^{-7}$ and runner-up 0.280. In the [common tensor](../data/T/invariant_OPE_comparison.csv), `parent_j > 3` selects the 98 triples outside sign alignment. Their relative discrepancy is $6.8964\times10^{-5}$. The fits share dimensions and initialization information. |

## Other archived measurements

The [C117 central-charge estimators](../data/lattice/C117/central.csv) and [sensitivity table](../data/lattice/C117/central_sensitivity.csv) document the scale of the quoted systematic uncertainty. The six `final` rows of the [relative-sign table](../data/lattice/C117/relative_signs.csv) give the 42 comparisons. [Crossover measurements](../data/lattice/C117/crossover.csv) supply the lattice trajectory in Fig. 3(b).

The [C148 estimators](../data/lattice/C148/central.csv) list the charge measurements on the selected branch at bond dimensions 24 and 28 (`h9` and `b9`). The [X tilted-cylinder data](../data/lattice/X/xtilted.csv) give $c=1.16281$ for `xhard28` at step 20 and rank 156. The [lattice workflow](../methods/lattice/README.md) explains the selection of runs.

The [perturbative flow tables](../data/flows/overview.csv) concern a separate calculation.

[Results](results.md) · [Table guide](../data/README.md) · [Disk discrepancies](disk-comparisons.md)
