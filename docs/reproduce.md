# Reproduce the numerical results

The five theory keys are listed in the [table guide](../data/README.md). Run the commands below from the repository root unless a workflow specifies otherwise. These four commands use Python 3.10 or later and its standard library.

```sh
python3 tools/check.py
python3 tools/reproduce.py
python3 tools/compare_ope.py
python3 examples/c117/check_currents.py
```

The package check verifies the CSV inventory and checksums, rank and coupling cross-references, and the offline explorer. The second command recomputes quantities quoted in the manuscript from the saved numerical inputs. The third prints the [disk comparisons](disk-comparisons.md) from the paired tables. The fourth uses exact rational arithmetic to check the current-exclusion witnesses against the saved block enclosures.

| Manuscript result | Inputs and replay |
|---|---|
| Summary, bulk dimensions and scalar gap plot | [Theory keys](../data/theories.csv), [candidate scalars](../data/relevant_scalars.csv), [rational benchmarks](../data/rational_gaps.csv), [boundary overlaps](../data/boundaries.csv) and [lattice dimensions](../data/lattice_comparison.csv). The smallest positive scalar per theory gives its gap. |
| Recurring charges in the repeat search | [Search code and run protocol](../examples/search/README.md), [promoted fits](../data/search/promoted_fits.csv), [ranked windows](../data/search/windows.csv) and [fourth-probe tests](../data/search/fourth_probe.csv). |
| Boundary crossing and strip spectra | [Arbitrary-precision crossing replay](../examples/README.md) and [strip data](../data/strips.md), including chosen complex ordered vertices. |
| Torus predictions from the boundary | [C117 frozen spectrum](../data/C117/disk_forecast.json) and [C148 frozen spectrum](../data/C148/torus_forecast.json). The script evaluates the eta-reduced partition function at the manuscript moduli, including the C148 control that replaces the first spin-one pair by two scalars at fixed dimension. |
| C148 disk and sphere reconstruction | [Disk replay](../examples/README.md) solves the two-bulk disk system from saved block evaluations, then compares the result with the archived sphere tensor. The [spin-six positivity test](../examples/c148/positivity/README.md) replays the exclusion for the earlier fit. |
| C117 duality and spinning operators | [Three-probe](../data/C117/order_disorder_3probe.csv) and [four-probe](../data/C117/order_disorder_4probe.csv) dimensions, [scalar couplings before duality](../data/C117/neutral_before_duality.csv), [boundary overlaps before duality](../data/C117/g_factors_ordinary.csv), [conditional spectrum premise](../data/C117/spectral_hypothesis.json), [current-exclusion arithmetic](../examples/c117/README.md) and [level spacings](../data/C117/levels_below_6_536.csv). |
| X line symmetry | [Free scalar couplings](../data/X/unrestricted_scalar_ope.csv), [freely fitted overlap ratios](../data/X/boundary_ratios.json) and [lattice held-out contractions](../data/lattice/X/xline_h6_late.csv). Rows with at most one light scalar give the quoted 300 triples. |
| T and its proposed orbifold | [Free fit and gauging comparisons](../data/T/README.md). The script ranks the nonidentity sign assignments and compares the 98 common couplings outside sign alignment. |
| Perturbative trajectories | [Fixed-point and spectrum replay](../methods/flows/README.md), [flow summary](../data/flows/overview.csv) and [near28 crossover measurements](../data/lattice/C117/crossover.csv). The crossover series is a lattice trajectory. |
| Lattice tests | [Transfer-matrix and TNR replay](../methods/lattice/README.md), [starting weight matrices](../data/lattice/seeds.csv), [C117 relative signs](../data/lattice/C117/relative_signs.csv) and [lattice data guide](../data/lattice/README.md). |

See the [evidence guide](evidence.md) for the limits of each test and the missing numerical records. The archived comparisons and kernels cover different stages of the numerical work. The original research also used case-specific joint-fit continuation, Virasoro block precomputation, modular interval construction and lattice tuning. The workflows here start from the published snapshots where those upstream stages are required. The exact conditional band and annulus endpoints are supplied as data. The current-exclusion replay uses the saved block intervals.
