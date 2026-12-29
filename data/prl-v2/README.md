# Manuscript tables · PRL v2

These 33 CSVs reproduce the numerical tables distributed with *1d bootstrap is all you need*. The [theory index](../theories.csv) and [boundary index](../boundaries.csv) add the names used in earlier fits. The [explorer](../../explorer.html) works offline. Decimal strings preserve the inputs used in the calculations. Their length does not establish accuracy.

## Theory numbers and spectra

[Table I](catalogue.csv) uses the proposed central charge group (`family`), then the unrounded scalar gap. Use `theory` for current numbers, `previous_v2` for earlier versions of the Letter and `source_id` for saved fits. The pairs 4/5, 7/8 and 11/13 exchanged numbers. For example, raw `T4hat` is T4 and raw `T4` is T5. T10–T13 form one proposed family despite small differences in fitted charge. The order of T14 and T15 is conventional. Their second scalar dimensions distinguish them.

| Result | Data and conventions |
|---|---|
| Table I and Figure 1 | [First two scalars](first-scalars.csv), [gap coordinates](gaps.csv) and [rational comparisons](rational-gaps.csv). The seven rational entries occupy six distinct points. |
| Table S1 | [321 light primaries](light-primaries.csv), [547 modular intervals](modular-bands.csv) and [counts and conditional bounds](modular-counts.csv). Count both spin orientations and all multiplicities. Intervals are assumptions of a completeness test. |
| Figure 2 | [678 accepted line fits](line-fits.csv) and [recurrent windows](line-windows.csv). The latter allow one vote per batch. |
| Table II and Figure 3 | [65 scalar comparisons](scalars.csv) and [flow levels](flow.csv). Use Table II for the refined values in T1–T5. The common modular test uses separate fits. |
| Relations between theories | [27 involution tests](involutions.csv), [T10 and T12 twisted comparison](twisted.csv) and its [signed levels](twisted-levels.csv), [singlet tests](singlets.csv) and [T14 versus T15 circle comparison](circle-test.csv). Surviving tests leave a proposed symmetry possible. |
| Table S2 | [Lattice weights](lattice-models.csv), [summary](lattice-comparisons.csv) and [levels at three bond dimensions](lattice-levels.csv) for T6, T9, T10, T14 and T16. States start at zero. Forecasts predate the final fits. These levels include descendants. |

## High spins and spacings

* [Lowest twists](first-twists.csv) give bounds on Δ − |J|. [T1 ranks](T1-twist-ranks.csv) resolve both charges for Figure 6. The minima of the two lower endpoints, upper endpoints and fitted values are computed separately. The [T1 extension](T1-bands.csv) and [T2 bands](T2-bands.csv) assume separate completeness cutoffs. The [moment counts](twist-counts.csv) compare two truncations.
* [Bulk levels](bulk-levels.csv) retain one spin orientation. For Figure 7, [spacings](spacings.csv) compare neighbors in the same sector. [Bins](spacing-bins.csv), [window tests](spacing-tests.csv) and [close pairs](close-pairs.csv) record the histogram and stability checks. The higher-energy T1 spacing fit and the 245-band hypothesis for the twist extension are distinct inputs.

## Boundaries

| Key | How to read it |
|---|---|
| [Table III label map](T1-boundary-labels.csv) | All 15 T1 triples in increasing order of g on the + member. `A01+`, `A01-` and `A01_0` denote the first triple. The last three columns record the proposed η and N actions. |
| [Branes](branes.csv) and [counts](counts.csv) | Identify each brane by `theory` and `label`. Join the counts by `theory`. Each of the 384 candidates counts once. The fitted gap is the first nonidentity self weight. `checked_range` marks the 78 entries within the completeness tests in Figure 8. The 261 direct vacuum tests use the stated scalar assumptions. Other entries use orbit relations. |
| [Matrix elements](boundary-ope.csv) | Join on `theory` with the [strip index](../boundary_ope_index.csv). T1 uses A01_0 at both ends and T2 uses A at both ends. The imaginary flag selects the real or imaginary component. Zeros enter the second moment. Only allowed rows enter the normalized fourth moment. |
| [Companion boundary table](../boundaries.csv) | The same 384 records with legacy IDs, orbit positions and fit status. T4 and T5 share orbit IDs across the proposed gauging. T4 has 27 pairs and 23 fixed ends. T5 has 23 pairs and 27 fixed ends. |
| [Annuli](../annuli.csv) | Use the current theory plus both endpoints, in either order. The [strip guide](../strips.md) covers the earlier fits and ordered vertices. |

See the [manifest](../manifest.csv) for row counts and checksums. Run `python3 tools/check.py` from the repository root to verify the tables, identifiers and generated views.
