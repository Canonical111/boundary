# Reading the results

The [theory index](../data/theories.csv) follows Table I for all 17 candidates. The [manuscript data](../data/prl-v2/README.md) include all ten proposed central charges, the tests at common charge and the numerical inputs to the figures. Below, T1–T5 have additional data from earlier fits. The [table guide](../data/README.md) translates the original labels and the [method](method.md) explains the crossing equations.

## Where to find each result

| Paper topic | Data and checks |
|---|---|
| Table I and Figure 1 | [Central charges and proposed symmetries](../data/prl-v2/catalogue.csv), [first two scalar dimensions](../data/prl-v2/first-scalars.csv), [gap coordinates](../data/prl-v2/gaps.csv) |
| Theories at common charge | [Involution tests](../data/prl-v2/involutions.csv), [twisted levels](../data/prl-v2/twisted-levels.csv), [circle comparison](../data/prl-v2/circle-test.csv) |
| Modular tests | [Light primaries](../data/prl-v2/light-primaries.csv), [input bands](../data/prl-v2/modular-bands.csv), [counts](../data/prl-v2/modular-counts.csv) |
| Elementary boundaries | [384 candidates](../data/boundaries.csv), [17,834 unordered strip pairs](../data/annuli.csv), [counts through each cutoff](../data/prl-v2/counts.csv) |
| High-energy tests | [Lowest twists](../data/prl-v2/first-twists.csv), [level spacings](../data/prl-v2/spacings.csv), [boundary matrix elements](../data/prl-v2/boundary-ope.csv) and [their strip labels](../data/boundary_ope_index.csv) |
| Bootstrap and tensor network renormalization (TNR) | [65 scalar comparisons for T1–T5](../data/lattice_comparison.csv), [five further lattice models](../data/prl-v2/lattice-comparisons.csv) |
| Boundary-changing operators | [Strip spectra and selected vertices](../data/strips.md) for T1–T5 |
| Looking for a boundary | [Repeat search and saved windows](../examples/search/README.md), [boundary crossing examples](../examples/README.md) |
| Reconstructing the bulk | [One-point data](../data/C117/one_points.csv), [bulk-to-boundary couplings](../data/C117/bulk_boundary.csv), [disk and sphere comparison](../data/C148/arc455.csv) |
| Checks on closed surfaces | [C117 frozen spectrum](../data/C117/disk_forecast.json), [C148 frozen spectrum](../data/C148/torus_forecast.json), [C148 truncation study](../data/C148/closed_surfaces.csv), [all relevant scalar triples](../data/scalar_OPE.csv) |
| The theory below 8/7 | [A01_0 and A02+ fits](../data/C117/audit.csv), [boundary states](../data/C117/g_factors.csv), [strips](../data/C117/strips.csv) |
| Spinning operators | [Low spins for T1–T5](../data/spinning_below_3.csv), [C117 bands](../data/C117/bt105.csv), [conditional twists](../data/C117/gaps_final.csv) |
| Proposed flows | [Endpoint estimates](../data/flows/overview.csv), [parafermion and orbifold](../data/flows/PF5/both-flows.csv), [flow out of C148](../data/flows/C148_to_PF5C/spectrum.csv) |
| Symmetry and gauging | [X sectors](../data/X/exact_scalar_ope.csv), [common triples](../data/T/invariant_OPE_comparison.csv), [all six comparisons](../data/T/README.md) |
| Lattice checks | [Summary](../data/lattice_summary.csv) and [model-specific measurements](../data/lattice/README.md) and [TNR replay](../methods/lattice/README.md) |

## T1 (C117) at c ≈ 1.11752526217

The independent two-probe fits on `A01_0` (A) and `A02+` (C₊) give charges near 1.11752526214 and 1.11752526136. On `A01_0`, the first and third components of $(c^A_{111},c^A_{112},c^A_{122},c^A_{222})$ are smaller than $5\times 10^{-10}$ in magnitude. The other two are approximately 1.66514 and −0.49646. Both probes are reflection even. An internal sign symmetry acting oppositely on them explains the small components.

The [45 T1 candidates](../data/prl-v2/T1-boundary-labels.csv) form 15 proposed duality triples ordered by increasing $g(A_i^+)$. Table III shows the first five. In each row below, the fixed end is $A_i^0$ and the exchanged pair is $A_i^\pm$. The [earlier summary](../data/legacy/boundaries.csv) combines the two signs and covers the first four triples.

| Orbit | Fixed end | Exchanged pair | Earlier labels (fixed, pair) | Fixed $g$ | Pair $g$ per image |
|---|---|---|---|---:|---:|
| A01 | `A01_0` | `A01+`, `A01-` | A, B± | 0.515396 | 0.364440 |
| A02 | `A02_0` | `A02+`, `A02-` | D, C± | 0.647279 | 0.457695 |
| A03 | `A03_0` | `A03+`, `A03-` | H, F± | 0.891941 | 0.630698 |
| A04 | `A04_0` | `A04+`, `A04-` | G, E± | 0.924501 | 0.653721 |
| A05 | `A05_0` | `A05+`, `A05-` | J, I± | 1.312962 | 0.928404 |

The earlier fit marked A01 and A02 as core and A03 and A04 as tentative. In the current [annulus fits](../data/prl-v2/branes.csv) five T1 boundaries have first positive self weight above one. These are `A01+`, `A01-`, `A01_0`, `A02+` and `A02-`.

The proposed self-orbifold has six even and five odd relevant scalars. For the lightest odd field the first two nonzero diagonal couplings have magnitudes 0.43955731 and 0.97493584. The [final tensor](../data/C117/Oy19_scalar.csv) imposes selection rules. Entries fixed at zero cannot independently demonstrate those rules.

**Scope of the spin bounds.** Figure 6 uses [charge-resolved ranks](../data/prl-v2/T1-twist-ranks.csv) with 291 input intervals through spin 20. The [earlier calculation](../data/C117/gaps_final.csv) is separate. Its conditional exclusion of extra chiral primaries through spin 24 assumes a compact unitary theory, a unique vacuum, parity, integer spin, a nonanomalous internal ℤ₂, equality of the orbifold and original spectra and the 245 specified nonchiral multiplets with no extra ones below Δ = 12. The conditional lower bound on the boundary overlap is 0.3644395. The trial joint spectrum at spins 13 through 15 failed modular tests. Keep the low-spin estimates separate from that extrapolation.

## T2 (C148) at c ≈ 1.14810343

The 13 relevant scalar dimensions are distinct and all fitted self-couplings are nonzero. This disfavors a nontrivial sign action on these fields. With the same dimensions and aligned signs, the reference eight-boundary disk reconstruction matches all 455 signs of the sphere fit. The median absolute difference is about $6.4\times10^{-5}$. The largest absolute difference is 0.09283 for $C_{13,13,13}$. The reference disk extraction gives 1.5490 and the sphere fit gives 1.4562. This coupling enters the perturbative flow out of C148.

The [comparison of all eight settings](disk-comparisons.md) shows how sensitive the reconstruction is to the choice of boundaries. The reference is `option0` in [arc455](../data/C148/arc455.csv). Using only G, H and J (`option2`) gives 110 sign mismatches and a maximum absolute difference of 11.75075 for ranks (5, 11, 11).

The [truncation study](../data/C148/closed_surfaces.csv) separates a frozen torus prediction from residuals of fitted sphere equations. In the torus test at $\tau=i/0.9$ the discrepancy falls from 0.019 at Δ < 0.3 to about $2\times10^{-11}$ at Δ < 7.5. Agreement for light fields does not extend automatically to heavy exchanges. Positivity ruled out a spin-six coupling at Δ ≈ 6.895 in an earlier fit.

## T3 (X) at c ≈ 1.16207792

The proposed $\mathrm{SO}(3)_7$ lines place the 13 relevant scalars into four sectors. Only rank 9, at Δ ≈ 1.16562, is a singlet. The [scalar tensor](../data/X/exact_scalar_ope.csv) uses enforced line relations. Its `allowed` column classifies 129 forbidden and 326 allowed couplings. The [line action on boundaries](../data/X/exact_open_boundaries.csv) includes predicted images beyond the six fitted ends. The [moving spectrum](../data/X/em6s_spectrum.csv) keeps the two spin orientations separate.

## T4 and T5 at c ≈ 1.1713545

The parent T5 (`T`) has eight invariant and five odd relevant scalars. Seven projected twisted fields replace the five odd ones after gauging. Match the [shared fields](../data/T/working_scalars.csv) by label. Rank 1 in T5 becomes rank 2 in T4 (`T_gauged`).

The parent and orbifold fits share dimensions and initialization information. They used 22 of the 120 invariant triples to align field signs. For `full` the relative discrepancy on the remaining 98 is $6.9\times10^{-5}$. Those 98 triples were excluded only from sign alignment. The [individual comparisons](../data/T/invariant_OPE_comparison.csv) give raw and aligned signs.

The discrepancy depends on the run. It reaches 0.95% in `fixed_boundary` and 3.56% in `cold`, with one sign mismatch in `cold`. The [complete comparison](../data/T/README.md) gives all six variants and the limitations of the recorded inputs. The [largest individual disk differences from the joint fits](disk-comparisons.md) are 0.12005 for T5 and 0.22927 for T4. Restricting the comparison to triples with all three ranks above five gives relative discrepancies of 8.84% in the parent and 12.51% in the orbifold.

The gauged theory has a lighter scalar, Δ ≈ 0.0549125, and the smallest observed boundary overlap changes from about 0.244952 to 0.173207.

## Flows and microscopic checks

The proposed flows from the five-state parafermion theory and its charge conjugation orbifold share T1 as an endpoint. The parafermion estimate for the infrared charge changes from 1.10673 at quadratic order to 1.11926 at cubic order. The fifth twist remains discrepant. For the proposed flow from T2 to the orbifold, the low dimensions agree better than the shift in central charge. These perturbative comparisons leave the endpoints open.

| Candidate | TNR versus bootstrap RMS in Δ | Largest absolute difference | Rank |
|---|---:|---:|---:|
| T1 | 0.00083 | 0.00209 | 11 |
| T2 | 0.00277 | 0.00515 | 12 |
| T3 | 0.00411 | 0.00961 | 12 |
| T4 | 0.00336 | 0.00982 | 15 |
| T5 | 0.00207 | 0.00473 | 12 |

The [TNR comparisons](../data/lattice_comparison.csv) use the working dimensions. The T2 lattice branch was selected using the bootstrap charge. T4 and T5 share the measured invariant levels. Successive scale adjustments use vacuum energy, and convergence at fixed couplings remains open. The differences quantify agreement between calculations.

## Which claims can be checked directly?

The [evidence guide](evidence.md) identifies results with missing inputs and the limits of each check. The [reproduction guide](reproduce.md) lists the archived spectra, search programs, block data and lattice measurements. The [disk comparison](disk-comparisons.md) gives the largest discrepancies and separates the reference fit from the other extraction settings.
