# Table guide

Start with [theories.csv](theories.csv) for the 17 candidates in Table I or [boundaries.csv](boundaries.csv) for the 384 candidate elementary boundaries of T1–T5. The [PRL v2 guide](prl-v2/README.md) describes the 33 manuscript tables, including the [light primaries](prl-v2/light-primaries.csv) of all 17 theories and the [supplemental lattice tests](prl-v2/lattice-comparisons.csv).

## Theory numbers

Use `theory` (T1–T17) to join current tables. The [catalogue](prl-v2/catalogue.csv) gives the original calculation ID (`source_id`) and the earlier manuscript number (`previous_v2`). The earlier v2 pairs 4/5, 7/8 and 11/13 exchanged numbers. Several theories have the same proposed central charge. Use `family` to group them.

| Theory | Source ID | Companion key | Boundary archive key | Boundary count |
|---|---|---|---|---:|
| T1 | T1 | [C117](C117/) | C117 | 45 |
| T2 | T2 | [C148](C148/) | C148 | 49 |
| T3 | T3 | [X](X/) | C162 | 140 |
| T4 | T4hat | [T_gauged](T/) | T_gauged | 77 |
| T5 | T4 | [T](T/) | T | 73 |

`companion_key` links to the [seven original summary tables](legacy/) and the detailed fit folders. `brane_key` identifies the boundary archive. For example, a source ID of `T4` means the parent T5. A current `theory` of `T4` means the proposed orbifold. The T6–T17 data cover spectra and selected tests. The boundary catalogue and bulk scalar OPE tables cover T1–T5. A blank `boundary_count` means no count is available.

## Boundary labels

Look up one row per `theory,boundary`. In [branes.csv](prl-v2/branes.csv) the corresponding keys are `theory,label`. The vacuum overlap is `g`. The lowest positive self weight is `h_first` (`gap` in the manuscript table). The [counts and cutoffs](prl-v2/counts.csv) describe the conditional completeness tests in Figure 8. The 78 entries inside these ranges have `checked_range=1`.

`direct_vacuum_test=1` marks 261 boundaries where the test excluded a second vacuum directly under the specified scalar assumptions. The others rely on the proposed symmetry. `archive_status` preserves the fit history. Compare `g_fit` with `g_alternative` and `h_first` with `gap_alternative` to assess sensitivity to the truncation.

* **T1** has 15 triples in order of increasing $g(A_i^+)$. The [label map](prl-v2/T1-boundary-labels.csv) translates each `legacy_label` and gives the proposed actions of $\eta$ and $N$. The first pair `A01+`, `A01-` maps to B+, B−. Its fixed partner `A01_0` maps to A. T1 uses ASCII signs in current labels and U+2212 for the legacy minus.
* **T2** has 49 individual candidates. **T3** has 35 quartets. The `orbit` and `position` columns identify the generator and its line images.
* **T4 and T5** share 50 orbit labels across the proposed gauging. Each orbit links a pair on one side to a fixed boundary on the other. The [gauging guide](T/README.md) explains the parent and orbifold conventions. Preserve the Unicode minus sign in labels such as T4 `L−`.

The [earlier boundary table](legacy/boundaries.csv) has 34 rows covering 38 ends. Join using `companion_key,companion_boundary` against its `theory,boundary`. Four C117 rows each represent both signs of a pair. The archived and updated fits can give different weights. For example, the first self weight of T3 boundary D is 5.80346 in the catalogue and 5.81365 in the earlier fit.

The [strip guide](strips.md) explains the [17,834 annuli](annuli.csv) and selected ordered vertices. The [boundary OPE index](boundary_ope_index.csv) identifies the T1 and T2 strips used for [boundary matrix elements](prl-v2/boundary-ope.csv).

## Reading the files

Tables are UTF-8 CSVs with header rows. Empty cells denote missing or inapplicable entries. The decimal strings preserve the numerical inputs. Use them directly when checking interval endpoints. The [manifest](manifest.csv) gives paths relative to this folder, row counts excluding headers, column counts and SHA-256 digests for every data CSV except itself.

## Light spectra and couplings for T1–T5

* [Relevant scalars](relevant_scalars.csv) are ordered by increasing full dimension within each local theory. Join on `theory,i`. The rank `i` starts at one and excludes the vacuum. `Delta_work` gives the working spectrum, `Delta_for_OPE` the kinematics used in the amplitude fit. `C_iii` is the signed self-coupling. `label` and `amplitude_fit` preserve the fit identifiers.
* [Scalar OPEs](scalar_OPE.csv) use unit two-point normalization, with $C_{0ij}=\delta_{ij}$. Sort the three scalar ranks before lookup. A sign change of any scalar multiplies each entry by its sign once per occurrence. `selection` distinguishes imposed zeros from free entries, including small values predicted to vanish. Ordered boundary vertices can be complex and must retain their ordering.
* [Spinning primaries](spinning_below_3.csv) have Δ < 3. A `pair` row gives both spin orientations with `J` positive. A `signed` row is one orientation. The weights are $h=(\Delta+J)/2$ and $\bar h=(\Delta-J)/2$.
* [Lattice comparisons](lattice_comparison.csv) use lattice minus bootstrap at each scalar rank. [RMS differences](lattice_summary.csv) have equal weight per field. The [lattice folder](lattice/) contains the measurements relevant to the paper, including [relative signs](lattice/C117/relative_signs.csv), [C148 branch data](lattice/C148/central.csv), [X sector tests](lattice/X/xline_summary.csv) and [the gauged graph](lattice/T/g2compare_scalars.csv).
* [Flow estimates](flows/overview.csv) identify the assumed ultraviolet (UV) and infrared (IR) ends. Forward estimates predict the IR end and reverse estimates predict the UV end. [PF5](flows/PF5/) denotes the five-state parafermion and PF5/C its charge conjugation orbifold. [The C148 branch study](flows/C148_to_PF5C/) keeps alternate solutions for comparison.

The [reproducibility guide](../docs/reproduce.md) maps the manuscript tables and figures to their inputs and commands. The [lattice guide](lattice/README.md) documents the microscopic seeds and measurement tables. The repeat search publishes [promoted fits](search/promoted_fits.csv), [ranked windows](search/windows.csv) and [tests with a fourth probe](search/fourth_probe.csv).

## Fit conventions

### T1 · C117

The [two-probe rows](C117/audit.csv) are `r2101_trim_k18` for `A01_0` (A) and `r1101_trim_k18` for `A02+` (C₊). These self fits have slightly different charges. The joint `tylink3` fit supplies [strips](C117/strips.csv), [overlaps](C117/g_factors.csv), [one-points](C117/one_points.csv) and [couplings](C117/bulk_boundary.csv). In the strip table the first self weight excludes the identity. A changing strip starts at its ground field. In the one-point table `boundary_state` equals the vacuum overlap times `normalized`.

[Field labels](C117/Oy19_fields.csv) map scalar ranks to all-spin slots in the [conditional bands](C117/bt105.csv). Internal charge `g` is ±1 here. The vacuum overlap is `g0` in the boundary table. `eta` in the scalar file is the normalized duality eigenvalue on even fields, zero on odd fields. In the [scalar fit](C117/Oy19_scalar.csv) the flags `g` and `N` indicate imposed zeros.

Band row zero refers to $c$. Rows 1 through 245 refer to full dimensions. The initial radii apply to $u_0=(1-c)/12$ and $u_i=\Delta_i+u_0$. The final `bound` applies directly to `center` in $c$ or $\Delta$. The [earlier twist bounds](C117/gaps_final.csv) use $\Delta-|J|$ and preserve exact fractions and lower endpoint flags. The flag `trial_inside` only checks whether that one trial twist lies inside its individual interval. A spectrum can satisfy these separate intervals and still fail joint modular consistency, as happened at spins 13 through 15. The [spectral assumptions](../docs/results.md) are essential to these bounds.

For Figure 6 use the [charge-resolved ranks](prl-v2/T1-twist-ranks.csv) and [lowest twists](prl-v2/first-twists.csv) under the 291-interval hypothesis through spin 20.

### T2 · C148

The scalar fit `xp41` uses $c=1.1481034301303994$. For each scalar, the largest absolute diagonal coupling involving one of the first five probes fixes its sign to be positive. To compare the [scalar amplitudes](C148/relevant_opes.csv) with the [disk inversion](C148/arc455.csv), use `C_A_positive`. [One-point values](C148/one_points.csv) have their own dimensions. The [comparison guide](../docs/disk-comparisons.md) separates the reference disk extraction (`option0`) from the seven additional columns. The [spin catalogue](C148/xp41_fields.csv) includes the vacuum. In [closed-surface checks](C148/closed_surfaces.csv) read `status`, `truncation` and `note` with each value.

### T3 · X

The [moving spectrum](X/em6s_spectrum.csv) uses `em6s`. The [amplitude geometry](X/exact_joint_slots.csv) uses a smaller set of fields. The [scalar couplings](X/exact_scalar_ope.csv) have signs fixed by boundary A. The word `exact` in filenames indicates imposed line identities. The data remain numerical. Use `h_common` in [open channels](X/exact_open.csv) and `z` for the product of `g` and `B` in [one-points](X/exact_onepoints.csv).

### T4 · T_gauged and T5 · T

In [working scalars](T/working_scalars.csv) `orb` denotes T4 and `parent` denotes T5. The labels `E`, `O` and `T` denote shared invariant, parent odd and projected twisted fields. Use `D_fit` with the [amplitude table](T/working_cubics.csv) and `D_work` with the lattice measurements. The [boundary data](T/working_boundaries.csv) and [spin fits](T/moving_fields.csv) keep the two theories separate. The [invariant comparison](T/invariant_OPE_comparison.csv) changes sign once per occurrence of gauged rank 8. The [transfer table](T/transfer_tests.csv) includes all six variants. Read the [comparison guide](T/README.md) for shared inputs, the 22 alignment triples, the other 98 triples and the limits of the recorded run descriptions.
