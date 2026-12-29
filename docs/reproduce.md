# Reproduce the numerical results

The [table guide](../data/README.md) maps the 17 manuscript numbers to the original calculation IDs. The [PRL v2 tables](../data/prl-v2/README.md) give the inputs to the plots and quantitative comparisons. Run the commands below from the repository root unless a workflow specifies otherwise. These four commands use Python 3.10 or later and its standard library.

```sh
python3 tools/check.py
python3 tools/reproduce.py
python3 tools/compare_ope.py
python3 examples/c117/check_currents.py
```

The package check verifies the CSV inventory, checksums, numbering, cross-references and offline explorer. The second command recomputes selected comparisons from the archived inputs. The third prints the [disk comparisons](disk-comparisons.md) from the paired tables. The fourth uses exact rational arithmetic to check the current-exclusion witnesses against the saved block enclosures.

| Manuscript result | Inputs and replay |
|---|---|
| Table I and Figure 1 | Join [theories](../data/theories.csv) to the [first two scalar dimensions](../data/prl-v2/first-scalars.csv) by `theory`. The [gap coordinates](../data/prl-v2/gaps.csv) include six distinct rational points. |
| Table II | Join the [65 T1–T5 scalars](../data/relevant_scalars.csv) to the [lattice dimensions](../data/lattice_comparison.csv) by `theory,i`. Compare with `theory,rank` in [scalars.csv](../data/prl-v2/scalars.csv). |
| Table III | Filter [the boundary catalogue](../data/boundaries.csv) to T1 orbits A01–A05. Use [the label map](../data/prl-v2/T1-boundary-labels.csv) to identify each fixed end and its pair. |
| Figures 6 and 7 | [T1 twist ranks](../data/prl-v2/T1-twist-ranks.csv), [lowest twists](../data/prl-v2/first-twists.csv), [unfolded spacings](../data/prl-v2/spacings.csv) and [histogram bins](../data/prl-v2/spacing-bins.csv). |
| Figure 8 | For each theory count [individual boundaries](../data/boundaries.csv) with `g` strictly below the [cutoff G](../data/prl-v2/counts.csv). The counts in T1–T5 order are 10, 18, 28, 10 and 12. |
| Supplemental Material | [Modular counts](../data/prl-v2/modular-counts.csv), [assumed bands](../data/prl-v2/modular-bands.csv), [lattice models](../data/prl-v2/lattice-models.csv) and [lattice levels](../data/prl-v2/lattice-levels.csv). |
| Recurring charges in the repeat search | [678 accepted fits](../data/prl-v2/line-fits.csv), [search code and run protocol](../examples/search/README.md), [promoted fits](../data/search/promoted_fits.csv), [ranked windows](../data/search/windows.csv) and [fourth-probe tests](../data/search/fourth_probe.csv). |
| Boundary crossing and strip spectra | [Annulus summaries](../data/annuli.csv), [boundary matrix element index](../data/boundary_ope_index.csv), [arbitrary-precision crossing replay](../examples/README.md) and [strip data](../data/strips.md), including chosen complex ordered vertices. |
| Torus predictions from the boundary | [C117 frozen spectrum](../data/C117/disk_forecast.json) and [C148 frozen spectrum](../data/C148/torus_forecast.json). The script evaluates the eta-reduced partition function at the manuscript moduli, including the C148 control that replaces the first spin-one pair by two scalars at fixed dimension. |
| T2 (C148) disk and sphere reconstruction | [Disk replay](../examples/README.md) solves the two-bulk disk system from saved block evaluations, then compares the result with the archived sphere tensor. The [spin-six positivity test](../examples/c148/positivity/README.md) replays the exclusion for the earlier fit. |
| T1 (C117) duality and spinning operators | [Three-probe](../data/C117/order_disorder_3probe.csv) and [four-probe](../data/C117/order_disorder_4probe.csv) dimensions, [scalar couplings before duality](../data/C117/neutral_before_duality.csv), [boundary overlaps before duality](../data/C117/g_factors_ordinary.csv), [conditional spectrum premise](../data/C117/spectral_hypothesis.json), [current-exclusion arithmetic](../examples/c117/README.md) and [level spacings](../data/C117/levels_below_6_536.csv). |
| T3 (X) line symmetry | [Free scalar couplings](../data/X/unrestricted_scalar_ope.csv), [freely fitted overlap ratios](../data/X/boundary_ratios.json) and [lattice held-out contractions](../data/lattice/X/xline_h6_late.csv). Rows with at most one light scalar give the quoted 300 triples. |
| T5 and its proposed orbifold T4 | [Free fit and gauging comparisons](../data/T/README.md). The script ranks the nonidentity sign assignments and compares the 98 common couplings outside sign alignment. |
| Perturbative trajectories | [Fixed-point and spectrum replay](../methods/flows/README.md), [flow summary](../data/flows/overview.csv) and [near28 crossover measurements](../data/lattice/C117/crossover.csv). The crossover series is a lattice trajectory. |
| Lattice tests | [Transfer-matrix and TNR replay](../methods/lattice/README.md), [starting weight matrices](../data/lattice/seeds.csv), [C117 relative signs](../data/lattice/C117/relative_signs.csv) and [lattice data guide](../data/lattice/README.md). |

See the [evidence guide](evidence.md) for the limits of each test and the missing numerical records. The archived comparisons and kernels cover different stages of the numerical work. The original research also used case-specific joint-fit continuation, Virasoro block precomputation, modular interval construction and lattice tuning. The workflows here start from the published snapshots where those upstream stages are required. The exact conditional band and annulus endpoints are supplied as data. The current-exclusion replay uses the saved block intervals.
