# Testing the proposed gauging from T5 to T4

The parent T5 (`T`) and the candidate orbifold T4 (`T_gauged`) have the same working central charge, $c\simeq1.1713545$. Under the proposed gauging the eight invariant relevant scalars retain their interactions. The five odd scalars of the parent are replaced by seven projected twisted fields. The [working spectra](working_scalars.csv) use `parent` for T5 and `orb` for T4. Both sets of files live in this directory.

In the [boundary catalogue](../boundaries.csv), use `theory,boundary` to find an individual end. Match `orbit` across theories to follow the proposed gauging. For example, the fixed T5 boundary P corresponds to the T4 pair P and R. The 27 fixed boundaries and 23 pairs of T5 give 27 pairs and 23 fixed boundaries of T4. The [annuli](../annuli.csv) use the current theory numbers.

## What the comparison tests

Match the invariant fields by label before comparing couplings. Rank refers to increasing dimension within each theory.

| Shared field | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T5 parent rank | 1 | 3 | 5 | 6 | 8 | 9 | 11 | 12 |
| T4 orbifold rank | 2 | 3 | 6 | 8 | 9 | 10 | 13 | 14 |

The mixed fits used shared dimensions and information from the same initialization. They fitted the two tensors separately, without imposing internal symmetry zeros. Inputs included sphere, torus, disk, annulus, cylinder and boundary crossing equations. Use `D_fit` at $c=1.171354500615$ with the [working couplings](working_cubics.csv). The preferred estimates in `D_work` come from a different stage.

There are 120 unordered triples of eight invariant fields. The fit used 22 triples to align the field signs. The other 98 were left out of **sign alignment only**. The two reconstructions share inputs, so this is a consistency check with correlated errors. In the 120-row table, the 22 alignment entries satisfy `parent_j <= 3`. The other 98 satisfy `parent_j > 3`.

For the reference fit (`full`), reverse the sign once per occurrence of orbifold rank 8. The [individual comparisons](invariant_OPE_comparison.csv) retain the raw and aligned values. For example, the parent coefficient $C_{111}=1.55803950$ corresponds to $C_{222}=1.55804128$ in the orbifold. After alignment all 120 signs match. The reported relative norm of the difference uses the parent tensor as the reference.

## All six comparisons

The [original comparison table](transfer_tests.csv) contains five rows for each of six run labels. Values below are rounded from `norm`. The maximum absolute discrepancy and sign mismatch count refer to the 98 comparison triples.

| Run label | 22 alignment triples | 98 comparison triples | All 120 triples | Largest absolute difference on 98 | Sign mismatches on 98 |
|---|---:|---:|---:|---:|---:|
| `full` | 1.76 × 10⁻⁶ | 6.90 × 10⁻⁵ | 5.66 × 10⁻⁵ | 0.000169 | 0 |
| `fixed_joint` | 3.07 × 10⁻⁶ | 7.60 × 10⁻⁵ | 6.23 × 10⁻⁵ | 0.000202 | 0 |
| `fixed_boundary` | 1.50 × 10⁻⁴ | 9.45 × 10⁻³ | 7.78 × 10⁻³ | 0.0201 | 0 |
| `cold` | 1.28 × 10⁻⁴ | 3.56 × 10⁻² | 2.94 × 10⁻² | 0.0566 | 1 |
| `identified` | 0 | 0 | 0 | 0 | 0 |
| `fixed_identified` | 0 | 0 | 0 | 0 | 0 |

**How sensitive is the conclusion?** The $6.9\times10^{-5}$ in the reference comparison belongs to `full`. The `fixed_joint` result is close. The discrepancies in `fixed_boundary` and `cold` are larger, reaching about 0.95% and 3.56%. The run spread means that the reference fit alone cannot establish a common precision across all variants.

The available records give the following information about the assumptions.

* `full` is the mixed fit described above. Its results can be traced to the individual aligned triples.
* `fixed_joint` and `fixed_boundary` provide alternate comparisons. The archive does not specify which parameters were fixed or which observations each run used.
* `cold` has one sign mismatch. The archive does not specify how the starting values were generated or which inputs were shared.
* `identified` and `fixed_identified` give exactly zero discrepancies for the scalar triples. Both runs impose equality of the shared scalar couplings. They are constrained controls.

The original `test` labels are `light` for 22 entries, `test` for 98 and `all` for 120. The `g` and `b0` rows are separate diagnostics with 8 and 64 entries. They are outside the triple counts. The archive supplies no entry-by-entry key for these diagnostics. All rows have `phase=4`. The run labels and phase are retained verbatim. The original component fits are `eq_all,o_all` for `full`, `eq_ref,o_ref` for `fixed_joint`, `eq_tight,oq_restored` for `fixed_boundary`, `eq_cold,o_restored` for `cold`, `both_parent,both_orb` for `identified` and `tied_parent,tied_orb` for `fixed_identified`.

## Other checks and limitations

* **Moving dimensions.** The [five-probe comparison](moving_transfer.csv) uses a different group of 22 entries. Eight align signs and 14 test the agreement. In that calculation dimensions and charge could vary, with correlated starts. See [moving fields](moving_fields.csv) for the fitted spin orientations. These 22 entries do not identify the alignment subset of the mixed fit.
* **Internal signs.** The [sign scans](joint_sign_scan.csv) compare assignments of the odd fields using fitted couplings. The run labels in that table belong to the individual sides. The archive supplies no complete mapping to the six pair labels above.
* **Disk reconstruction.** Compare `disk` and `C` in [working cubics](working_cubics.csv). When at least two ranks are among the lightest five, the reported relative discrepancies are 0.036% for the parent and 0.070% for its orbifold. When all three ranks exceed five, these rise to 8.84% and 12.51%. This compares reconstructions within each theory. The table above compares the invariant sector across theories.
* **Boundaries.** The [strip spectra](strips.csv), [boundary overlaps](working_boundaries.csv) and [bulk-to-boundary coefficients](bulk_boundary.csv) accompany the [triangle comparisons](main_transfer.csv). In selected truncations the 16 `gauging` rows agree within $9.3\times10^{-6}$ in relative magnitude. The [separate tests on omitted boundary orderings](holdout_summary.csv) expose larger errors. For example, the parent run `xup` has a worst discrepancy of 0.00516. Some orbifold tests involving both P and R have errors of order one.

[Back to the results](../../docs/results.md) · [Table conventions](../README.md)
