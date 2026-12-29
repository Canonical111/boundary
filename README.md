# 1d bootstrap is all you need

**Dalimil Mazáč and Zechuan Zheng** · Numerical companion to the second version of the Letter

## [Interactive Figure 1 ↗](https://canonical111.github.io/boundary/figure1/) · [Data explorer ↗](https://canonical111.github.io/boundary/)

Select a point in Figure 1 to inspect a theory or compare two spectra side by side. The figure includes 17 numerical candidates and 7 known rational theories. The data explorer also covers 384 candidate boundary conditions.

[Table guide](data/README.md) · [Figures and checks](v2/) · [Offline spectrum viewer](v2/spectra.html) · [Search code](examples/search/README.md) · [Checks](#reproduce-the-results) · [Citation](#citation)

Can crossing symmetry on a line predict a two-dimensional conformal field theory? We search for boundary operator algebras, reconstruct the bulk using disk and annulus equations, and compare predictions with torus, sphere and lattice data.

The paper reports **17 candidate compact unitary 2d CFTs at 10 proposed central charges**. The [theory index](data/theories.csv) connects all 17 to their original calculation IDs. The [boundary index](data/boundaries.csv) covers **384 candidate elementary boundaries** in T1–T5. The evidence is numerical. Existence, symmetry assignments and orbifold relations remain open.

[![Scalar gap versus central charge for all 17 candidates and known rational theories, with a detail near c = 1.2.](v2/figures/gaps.png)](https://canonical111.github.io/boundary/figure1/)

## The seventeen spectra

Download [spectra.html](v2/spectra.html) with GitHub’s **Download raw file** button and open it offline to compare the light primaries by dimension and signed spin. The [catalogue](v2/data/catalogue.csv) connects the current paper labels to the original calculation IDs. The following values are rounded as in Table I.

| Theory | Calculation ID | c | First scalar Δ | Second scalar Δ | Proposed symmetry | ℤ₂ orbifold |
|---|---|---:|---:|---:|---|---|
| T1 | `T1` | 1.11752526 | 0.089471 | 0.129604 | Ising | T1 |
| T2 | `T2` | 1.14810343 | 0.065970 | 0.116075 | None detected | — |
| T3 | `T3` | 1.16207792 | 0.078077 | 0.105416 | SO(3)₇ | — |
| T4 | `T4hat` | 1.17135450 | 0.054912 | 0.089325 | ℤ₂ | T5 |
| T5 | `T4` | 1.17135450 | 0.089325 | 0.100381 | ℤ₂ | T4 |
| T6 | `C` | 1.17460103 | 0.058419 | 0.098604 | None detected | — |
| T7 | `Lhat` | 1.1746940 | 0.048661 | 0.077480 | ℤ₂ | T8 |
| T8 | `L` | 1.1746940 | 0.077483 | 0.111082 | ℤ₂ | T7 |
| T9 | `G` | 1.19838669 | 0.073883 | 0.092439 | None detected | — |
| T10 | `D` | 1.202106 | 0.073355 | 0.127879 | Rep(S₃) | T13 |
| T11 | `W` | 1.202106 | 0.073363 | 0.081776 | Rep(S₃) | T12 |
| T12 | `V` | 1.202106 | 0.081774 | 0.081776 | S₃ | T11 |
| T13 | `O` | 1.202106 | 0.175518 | 0.214806 | S₃ | T10 |
| T14 | `R39` | 1.20447554 | 0.076357 | 0.119411 | Ising | T14 |
| T15 | `K440` | 1.20447554 | 0.076357 | 0.097081 | Ising | T15 |
| T16 | `B372` | 1.20468654 | 0.072580 | 0.096524 | ℤ₂ | T17 |
| T17 | `B372hat` | 1.20468654 | 0.077678 | 0.096524 | ℤ₂ | T16 |

“Ising” denotes a proposed noninvertible symmetry whose topological lines obey the Ising fusion rules of Eq. (2). The last column gives the proposed orbifold, with a dash for no proposed match. The two scalar dimensions count multiplicity.

**Numbering change.** In v2 the gauged theory is T4 (`T_gauged`), and its parent is T5 (`T`). Earlier five-theory files call the parent T4 and the gauged theory T4-hat. Use the [label crosswalk](v2/data/catalogue.csv) to join files across versions. The source ID `T4` refers to the parent.

## Boundary conditions and couplings

Use `theory` with `boundary` for a boundary condition or with `i` for a scalar rank. The [numbering guide](data/README.md) explains how to translate earlier IDs. The original calculation folders keep their names.

| Theory | Original key | Smallest scalar Δ | Relevant scalars | Boundaries |
|---|---|---:|---:|---:|
| T1 | [C117](data/C117/) | 0.089471 | 11 | 45 |
| T2 | [C148](data/C148/) | 0.065970 | 13 | 49 |
| T3 | [X](data/X/) | 0.078077 | 13 | 140 |
| T4 | [T_gauged](data/T/) | 0.054912 | 15 | 77 |
| T5 | [T](data/T/) | 0.089325 | 13 | 73 |

In T1, the first triple `A01+`, `A01-`, `A01_0` corresponds to $A_1^+$, $A_1^-$, $A_1^0$ in the paper and B+, B−, A in the original fits. The [earlier summary](data/legacy/boundaries.csv) has 34 rows, some representing an exchanged pair. Use the current catalogue to count individual boundaries.

![The 65 relevant scalar primaries of T1–T5 on a common scale.](docs/scalars.svg)

## Explore the results

[Open the explorer in your browser](https://canonical111.github.io/boundary/) and select a theory. For T1–T5, choose a boundary by current or original label, follow the proposed symmetry action or select **Explore strips** to compare its [annuli](data/annuli.csv). The CSV button exports the filtered rows at stored precision.

To work offline, save [explorer.html](explorer.html) with GitHub’s **Download raw file** button and open it locally.

Try the [proposed gauging](data/T/README.md) from T5 to T4. In the [scalar OPE table](data/scalar_OPE.csv), compare `T5` at ranks (1, 1, 1) with `T4` at (2, 2, 2). Both values are close to 1.55804. A lighter twist field enters after gauging, so the same invariant field changes rank.

[Method and equations](docs/method.md) · [Results and limitations](docs/results.md) · [Numerical evidence](docs/evidence.md) · [Disk comparisons](docs/disk-comparisons.md) · [Perturbative flows](data/flows/overview.csv)

## Find the evidence

| Question | Starting point |
|---|---|
| Which charges recur in boundary crossing? | [Full search protocol](examples/search/README.md), [2,048 promoted starts](data/search/promoted_fits.csv) and [678 accepted results](v2/data/line-fits.csv) |
| Which fields lie below Δ = 2? | [321 light primaries](v2/data/light-primaries.csv) and [547 assumed modular intervals](v2/data/modular-bands.csv) |
| Which gaugings are compatible with the data? | [27 involution tests](v2/data/involutions.csv), [twisted sectors](v2/data/twisted-levels.csv) and [T4/T5 coupling comparison](data/T/README.md) |
| What checks come from the lattice? | [Supplementary measurements](v2/data/lattice-comparisons.csv), [17-spectrum comparison and fixed-weight tests](v2/checks/) |
| What happens at higher dimension? | [Twist bounds](v2/data/first-twists.csv), [bulk spectra](v2/data/bulk-levels.csv), [spacings](v2/data/spacings.csv) and [boundary matrix elements](v2/data/boundary-ope.csv) |
| Which boundary conditions were found? | [384 candidates](v2/data/branes.csv), [17,834 annuli](data/annuli.csv), [counting ranges](v2/data/counts.csv) and [two T1 annulus solutions for 1,035 strips](v2/t1/) |
| What are the detailed light data for T1–T5? | [65 scalar comparisons](data/lattice_comparison.csv), [58 spin records below Δ = 3](data/spinning_below_3.csv), [2,331 scalar OPE triples](data/scalar_OPE.csv) and [boundary-changing fields](data/strips.md) |
| How sensitive is the proposed gauging to the fit? | [All six comparisons](data/T/README.md) and [30 source rows](data/T/transfer_tests.csv) |

### Additional candidates beyond the paper

[P116 and P116hat](v2/additional/) are a separate proposed gauging pair near c = 1.25710655. The line and disk calculations gave repeatable low levels. Projected lattice measurements tracked the predictions, while both fixed-weight tests drifted strongly. These two spectra are outside the count of seventeen.

## Reproduce the results

With Python 3.10 or later, run the following from the repository root.

```sh
python3 v2/verify.py
python3 tools/check.py
python3 tools/reproduce.py
```

The first command checks the v2 tables and their links to the original calculations. Add `--strips` with NumPy installed to check both T1 annulus solutions. The other commands verify the companion tables and explorer and recompute comparisons from saved inputs. Rebuild the explorer with `python3 tools/build_explorer.py`. See the [v2 figure and table guide](v2/) and [reproduction guide](docs/reproduce.md).

## Earlier five-theory release

The [seven original summary tables](data/legacy/) retain their original keys and fitted values. The [table guide](data/README.md) explains how to map them to current records. The [33 manuscript tables](data/prl-v2/) are checked for byte-for-byte agreement with [v2/data](v2/data/).

## Research history

The original Codex conversation records the numerical search and follow-up checks for the candidate at $c\simeq 1.14810343$, including early fits and later revisions. [Read the full conversation](docs/history/execute-quantum-boundary-spaces.md) · [Original prompt and starter pack](docs/history/execute-quantum-boundary-spaces.md#original-inputs)

AI models carried out much of the numerical work and assisted with writing and revision. These included OpenAI’s GPT-6.3 Astra and Anthropic’s Claude Opus 5.5 and 5.6. The authors take responsibility for the research.

## Citation

Dalimil Mazáč and Zechuan Zheng, *1d bootstrap is all you need*, version 2, manuscript in preparation (2026).

[BibTeX](CITATION.bib) · [Citation File Format](CITATION.cff) · [MIT license](LICENSE)
