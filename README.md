# New irrational 2d CFTs from boundary bootstrap

**Dalimil Mazáč and Zechuan Zheng** · Numerical companion to our manuscript in preparation

[Paper citation](#citation) · [BibTeX](CITATION.bib) · [MIT license](LICENSE)

Can the operator algebra on a line predict a two-dimensional conformal field theory? We search for solutions of mixed Virasoro crossing on a conformal boundary, reconstruct bulk data with disk and annulus equations, and test the predictions on closed surfaces.

This repository collects **five candidate compact unitary CFTs at four central charges**. The last two form a proposed gauging pair. The evidence is numerical. In particular, the number of resolved primaries can change with the truncation.

[Method and equations](docs/method.md) · [Results and limitations](docs/results.md) · [Table guide](data/README.md) · [Gauging comparisons](data/T/README.md) · [Reproduce the results](docs/reproduce.md)

![Relevant scalar spectra of the five candidates on a common scale. Every marker represents one nonidentity scalar.](docs/scalars.svg)

| Theory | Data key | Working c | Smallest scalar Δ | Scalars with 0 < Δ < 2 | Proposed symmetry |
|---|---|---:|---:|---:|---|
| $\mathcal T_1$ | [C117](data/C117/) | 1.11752526217 | 0.089471 | 11 | Ising duality |
| $\mathcal T_2$ | [C148](data/C148/) | 1.14810343 | 0.065970 | 13 | None detected on these scalars |
| $\mathcal T_3$ | [X](data/X/) | 1.16207792 | 0.078077 | 13 | $\mathrm{SO}(3)_7$ lines |
| $\mathcal T_4$ | [T](data/T/) | 1.1713545 | 0.089325 | 13 | $\mathbb Z_2$ |
| $\widehat{\mathcal T}_4$ | [T_gauged](data/T/) | 1.1713545 | 0.054912 | 15 | Quantum $\mathbb Z_2$ |

## Explore the results

Download [explorer.html](explorer.html) using GitHub’s **Download raw file** button and open the file in a browser. It works offline. Choose a theory, inspect a scalar and look up its couplings to any pair of relevant scalars. The spinning spectrum, boundary overlaps and lattice comparisons have separate views.

For a first comparison, look up the parent coefficient `T,1,1,1` and the gauged coefficient `T_gauged,2,2,2`. Both are close to 1.55804. The same invariant field has a different rank because a lighter twist field enters after gauging.

| Question | Starting table |
|---|---|
| What are the light bulk operators? | [65 relevant scalars](data/relevant_scalars.csv) and [58 spin records below Δ = 3](data/spinning_below_3.csv) |
| Which reported numbers can I verify? | [Evidence and missing tables](docs/evidence.md) |
| How well do the disk couplings agree? | [Largest discrepancies and all eight C148 extractions](docs/disk-comparisons.md) |
| How do they interact? | [2,331 unordered scalar OPE triples](data/scalar_OPE.csv), including constrained zeros |
| Which boundaries were fitted? | [34 representatives and individual ends](data/boundaries.csv) and [strip spectra and boundary-changing fields](data/strips.md) |
| How sensitive is the proposed gauging to the fit? | [All six comparisons](data/T/README.md) and [30 source rows](data/T/transfer_tests.csv) |
| How do the dimensions compare with lattice estimates? | [Rank by rank](data/lattice_comparison.csv) and [summary](data/lattice_summary.csv) |
| Which models could flow to the candidates? | [Perturbative estimates](data/flows/overview.csv) for the flows involving the five-state parafermion and its orbifold |

Use `theory` and the one-based rank `i` together. Bulk dimensions Δ and boundary weights h have different meanings. The [table guide](data/README.md) records sign choices, multiplicities and differences between fit versions. Decimal places identify the inputs used in a calculation and carry no guarantee of accuracy.

## Check the package

With Python 3.10 or later, from the repository root, run

```sh
python3 tools/check.py
python3 tools/reproduce.py
```

The first command checks the tables and generated views. The second recomputes manuscript comparisons from the archived inputs, including the torus predictions, symmetry tests and lattice dimension errors. The reproducibility guide gives commands and dependencies for the boundary search, disk reconstruction, perturbative flows and lattice simulations. [Reproducibility guide](docs/reproduce.md)

## Research history

The original Codex conversation records the numerical search and follow-up checks for the candidate at $c\simeq 1.14810343$, including early fits and later revisions. [Read the full conversation](docs/history/execute-quantum-boundary-spaces.md) · [Original prompt and starter pack](docs/history/execute-quantum-boundary-spaces.md#original-inputs)

## Citation

If you use the data, examples or figures, please cite the accompanying manuscript.

> Dalimil Mazáč and Zechuan Zheng. *New irrational 2d CFTs from boundary bootstrap*. Manuscript in preparation (2026).

[Download BibTeX](CITATION.bib) · [Citation File Format](CITATION.cff)

The repository is distributed under the [MIT license](LICENSE).
