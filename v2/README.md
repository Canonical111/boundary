# Numerical guide to version 2

[Paper overview](../README.md) · [Catalogue](data/catalogue.csv) · [Offline spectra](spectra.html) · [Further checks](checks/) · [Additional candidates](additional/)

The 33 CSVs in [data/](data/) are the numerical tables used for the second version of the Letter and its supplement. Stored digits identify the inputs used in a calculation and often exceed the estimated accuracy. In particular, two nearly equal fitted charges may refer to a single proposed bulk central charge.

## Figures and tables

| Paper item | Inputs and code |
|---|---|
| Table I and Figure 1 | [First scalars](data/first-scalars.csv), [gap coordinates](data/gaps.csv) and [rational comparison](data/rational-gaps.csv) |
| Figure 2 | [Accepted starts](data/line-fits.csv), [ranked windows](data/line-windows.csv) and [original search](../examples/search/README.md) |
| Figures 3–5 | [Trajectory](data/flow.csv), [proposed identifications](data/catalogue.csv) and [graph weights](data/lattice-models.csv) |
| Figure 6 | [Lowest twists](data/first-twists.csv) and [charge-resolved ranks](data/T1-twist-ranks.csv) |
| Figure 7 | [Levels](data/bulk-levels.csv), [spacings](data/spacings.csv) and [bins](data/spacing-bins.csv) |
| Figure 8 | [Boundary catalogue](data/branes.csv) and [checked ranges](data/counts.csv) |
| Tables II and III | [Scalars](data/scalars.csv), [T1 labels](data/T1-boundary-labels.csv) and [T1 annulus data](t1/) |
| Tables S1 and S2 | [Conditional modular counts](data/modular-counts.csv), [intervals](data/modular-bands.csv), [lattice forecasts and measurements](data/lattice-levels.csv) |

From this directory, run the following to check the release and regenerate the figures. The checks compare recorded results. They do not solve the original crossing or modular optimization problems.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
python3 verify.py --strips
python3 build_viewer.py
python3 figures/plots.py
(cd figures && pdflatex -halt-on-error diagrams.tex)
```

The default checks and viewer builder use the Python standard library. The strip check requires NumPy. [plots.py](figures/plots.py) uses NumPy and Matplotlib to write five PDFs for Figures 1, 2 and 6–8. [diagrams.tex](figures/diagrams.tex) builds Figures 3–5 in order using pdfLaTeX, the standalone class and TikZ. Its portable font settings can change glyph metrics. [flows-v2.tex](figures/flows-v2.tex) embeds the coordinates for the trajectory, which are also supplied in [flow.csv](data/flow.csv). The other two diagrams use [gauging-v2.tex](figures/gauging-v2.tex) and [graphs-v2.tex](figures/graphs-v2.tex).

## Sources and scope

The data folder preserves the 33 tables used for the version 2 figures and comparisons. The [T1 archive](t1/) adds the two annulus solutions from boundary catalogue 22. The [follow-up checks](checks/) and [additional candidates](additional/) are separate extracts from the research archive. The catalogue and the search reports share the same calculation IDs. Some later computations use different cutoffs, updated dimensions or additional assumptions. Keep those versions separate when comparing numbers.

The [original search package](../examples/search/README.md) describes the numerical engine. The [original prompt history](../docs/history/execute-quantum-boundary-spaces.md) records the discovery of T2. Raw solver workspaces, complete high-order block arrays and the full sets of modular functionals are outside this release.

## Reading the tables

### Seventeen spectra and tests at common central charge

**[The theory index](data/catalogue.csv)** maps the current Table I numbers (`theory`) to the calculation IDs (`source_id`), the earlier draft numbers (`previous_v2`) and the keys used in the five-theory companion (`companion_key`). Use `source_id` for joins to the original calculations. In particular, raw `T4hat` is now T4, and raw `T4` is now T5. Compared with the previous draft, the pairs 4/5, 7/8 and 11/13 exchanged numbers.

The order is by proposed central charge, then by unrounded fitted scalar gap. `family` gives the first member of each of the ten groups. Use that grouping even when `c_fit` differs slightly, especially for T10–T13. The small gap difference for T14 and T15 only fixes a convention. Their second scalars distinguish them. All three orbifold columns use current numbers. The groups, symmetries and orbifold identifications are conjectural. Empty orbifold fields indicate no proposed match.

Run `python3 check_labels.py` to verify the numbering, figure coordinates and links between spectra, gaugings, lattice levels and branes.

* **[first-scalars.csv](data/first-scalars.csv)** supplies the first and second nonidentity scalar dimensions in Table I. For T1 through T5 the entries use the higher-precision fits of Table II. The other rows use the scalar lists in **[light-primaries.csv](data/light-primaries.csv)**. Entries are ordered with multiplicity. Figure 1 uses the same symbol for all candidates. Two pairs overlap on the plot.
* **[light-primaries.csv](data/light-primaries.csv)** lists the 321 nonidentity primaries with fitted dimensions below two in the modular pair tests. Count multiplicity and signed spin separately. The central values determine n and the number of scalars n₀ in Table S1. These fits can differ slightly from the final fits of Table II.
* **[modular-bands.csv](data/modular-bands.csv)** gives the 547 assumed primary dimensions across the seventeen spectra in the common modular test of Table S1. Each row specifies one required state, with fixed signed spin and the quoted interval radius. The count M includes states through 2.72. **[modular-counts.csv](data/modular-counts.csv)** gives the central values of c, counts, number of intervals crossing two, and two bounds from the saved modular functionals. Each additional primary from 0.055 through 2 costs at least the value in the cost column. The upper column bounds the available contribution. The ratio upper/cost is below one in every row. The windows are hypotheses, and the exclusion alone cannot establish that the input states exist.
* **[involutions.csv](data/involutions.csv)** summarizes all 27 tests using the assumptions of Eq. (S1). The columns count possible invariant multiplicities and how many assignments survive. A surviving assignment is compatible with the tests performed and requires independent evidence for a symmetry.
* **[twisted.csv](data/twisted.csv)** gives the transposition-sector comparison between T10 and T12 as a function of the disk angular order. T and H denote integer and half-odd-integer spin. **[twisted-levels.csv](data/twisted-levels.csv)** contains the 72 signed comparisons at angular order 26 through 3.75. Negative half-odd-integer spins are obtained by reflection.
* **[singlets.csv](data/singlets.csv)** gives diagonal OPE coefficients of the lightest scalar with a scalar absent in the other theory at the same central charge. Each fit label denotes a separate numerical determination.
* **[circle-test.csv](data/circle-test.csv)** gives the comparison in Eq. (S3) at both quoted cutoffs. The left list is T14 supplemented by the uncancelled terms of circle a. The right list is T15 supplemented by those of circle b. Blank entries mark unmatched levels. Matching fixes the spin and proposed parity. The tolerances are 0.0025 for scalars and 0.0006 for fields of nonzero spin.
  The table uses E+T for T15. Replacing it by E+O while keeping the towers and matching rules fixed gives 69 matches on lists of 75 and 71 through 3.75. The comparison of O with T alone is a separate test.

### Boundary search and light data

* **[line-fits.csv](data/line-fits.csv)** contains the 678 accepted fits in the repeated line-only experiment. Figure 2 uses bins of width 0.0001 with edges at integer multiples of the width. The figure shows the region from 1.110 to 1.205. **[line-windows.csv](data/line-windows.csv)** ranks recurrent windows of width 0.00002 by distinct batches, allowing one vote per batch. These counts answer different questions. The full set of 2048 promoted fits is in [the full search archive](../data/search/promoted_fits.csv).
* **[gaps.csv](data/gaps.csv)** gives the 17 candidates and 6 distinct rational coordinates in Figure 1. **[rational-gaps.csv](data/rational-gaps.csv)** records exact fractions and the 7 [QFT Zoo landscape](https://nathansbenjamin.github.io/QFT_Zoo/#/landscape) entries with 1.10 ≤ c ≤ 1.21. Entries at the same coordinates share a marker. The `spectrum` paths refer to the [QFT Zoo repository](https://github.com/nathansbenjamin/QFT_Zoo). We verified the lowest positive scalar dimension in each partition function. The point at (6/5, 1/5) also represents SU(3)₂/U(1)².
* **[scalars.csv](data/scalars.csv)** matches the 65 relevant scalar entries to the subsequent TNR measurements in Table II. The two orbifold-related spectra share eight even scalars.
* **[flow.csv](data/flow.csv)** gives the cylinder circumference and lightest periodic odd and projected twisted levels for the near-parafermion trajectory at bond dimension 28. Figure 3 uses the base-two logarithm of the circumference.

### Lattice tests

* **[lattice-models.csv](data/lattice-models.csv)** gives the upper triangle of the symmetric nearest-neighbor weight matrices used in Table S2. Indices start at zero. Missing weights vanish. The nonzero off-diagonal entries give the edges of the T10 and T14 graphs at bottom center and bottom right of Figure 5.
* **[lattice-comparisons.csv](data/lattice-comparisons.csv)** gives the five models compared at bond dimensions 28, 32 and 36. L is the starting cylinder circumference. Each forecast was recorded before this TNR comparison. **[lattice-levels.csv](data/lattice-levels.csv)** gives the ordered levels used to compute the errors, with the median of the final three readouts at each bond dimension. The difference is TNR minus forecast. The five lowest scalars entered the graph selection. The remaining eleven levels are the next three scalars and the first eight positive spin-one levels, including descendants. The forecasts can differ slightly from later fits in Table I.

### Bulk spectra and spacings

* **[bulk-levels.csv](data/bulk-levels.csv)** contains 442 and 273 nonidentity primary orbits in the 27 December spacing analysis. Take one spin orientation. For T1 the eigenvalue of the duality line is the duality sign times the square root of two. For T2 the charge column is a dummy 1 and there is no internal subdivision. A zero in the used column denotes a sector with fewer than four levels. The upper dimension cuts 15.10 and 10.76 are exclusive.
* **[spacings.csv](data/spacings.csv)** contains the 651 adjacent pairs in the retained sectors. For the smooth unfolding let a = (c−1)/24, p² = (Δ−J)/2−a and P² = p²+J. Use the integral of v(p)v(P) dp/P with v(x) = cosh(4π√a x) − exp[−8π²(1−a)x²]. Normalize the differences to mean one separately in each sector. **[spacing-bins.csv](data/spacing-bins.csv)** gives bin masses, mean GOE masses and marginal lower and upper simulation quantiles for spectra with matched sector sizes. The last bin collects spacings of at least 3.
* **[spacing-tests.csv](data/spacing-tests.csv)** gives the full and upper-band measurements. Cut the spectrum before testing sector size and renormalizing. The GOE short-gap expectations here and in the plotted histograms come from separate finite simulations. The text quotes rounded expectations. **[close-pairs.csv](data/close-pairs.csv)** contains the union of short pairs in both windows. The reconstruction test removes the positions and coupling directions in a validation fit with the surrounding spectrum fixed. Its original separation can differ from the histogram separation. Ten early T2 gaps have separate band checks and blank recovery columns.

### Lowest twist at fixed spin

* **[first-twists.csv](data/first-twists.csv)** gives the lowest nonidentity bulk Virasoro primary twist τ = Δ − |J| at each spin. Figure 6 plots T1 at spins 2–20. The dashed line marks θ = (c−1)/12. The columns `lower` and `upper` are conditional bounds. The markers use `mixed_fit` from the fit named in `fit`. An empty entry means only bounds are tabulated. The number of assumed input levels is `input_ranks`.
* **[T1-twist-ranks.csv](data/T1-twist-ranks.csv)** records the ordinary sectors of the charge-resolved T1 calculation. The 291 pairs of `input_lower` and `input_upper` are the earlier twist intervals at fixed spin, charge and rank. The calculation assumes completeness below Δ ≃ 10.044, parity, a nonanomalous ℤ₂ and self-duality. The output has 297 ranked levels and four bounds on the first even twist (spins 16, 17, 18 and 20) with unresolved multiplicity. No half-integer spins enter Figure 6. As in Appendix A, count a parity pair once.
* **T1 through spin 20.** For each spin take the minimum of the two first-twist lower endpoints, and separately the minimum of the upper endpoints. Take the smaller of the two `first_fit` values for the marker. Circles denote even primaries and triangles denote odd ones. The fit includes the twisted trace. At spin 18 the two intervals overlap. At spin 20 the odd sector gives the interval [0.01105234, 0.01867434] to eight decimal places, with fitted twist 0.01244321. The Letter rounds the bounds outwards. Fitted positions can fall outside very narrow intervals. The largest such discrepancy in the plotted minima is about 3.4 × 10⁻⁷ at spin 13.
* **T1 above spin 20.** The bounds at spins 21–31 and the current exclusion through spin 45 use the separate 245-interval hypothesis in **[T1-bands.csv](data/T1-bands.csv)**, with no additional primary below Δ = 12. Row zero records c and a radius on u₀ = (1−c)/12. On the other rows the central value is Δ and the initial radius applies to Δ+u₀. The spacing fit in **[bulk-levels.csv](data/bulk-levels.csv)** leaves bands 191 and 204 unoccupied. Its levels at 10.835412 and 10.887706 fall between those bands, and 11.944904 is a 29th neutral scalar below 12 for 28 slots. These higher-spin bounds remain in the table and are omitted from Figure 6.
* **T2.** Appendix A summarizes these results. **[T2-bands.csv](data/T2-bands.csv)** gives the 178 input intervals with radii on c in row zero and on Δ thereafter. We assume completeness below Δ = 9. The bounds extend through spin 21. The fit through spin 10 is the one used for the spacing analysis. The longer fit with cutoff 11.35 supplies spin 11. Neither the T1 extension nor the T2 spin-11 point changes Figure 7.
* **[twist-counts.csv](data/twist-counts.csv)** compares counts in two truncated moment fits. A blank comparison means the earlier fit did not extend to that spin. These moment fits do not contribute to the spacing histograms.

### Matrix elements and branes

* **[T1-boundary-labels.csv](data/T1-boundary-labels.csv)** maps the 45 elementary boundaries of T1 to the labels in the original C117 fits. The 15 triples are ordered by increasing $g(A_i^+)$. Table III shows the first five. For example, `A01+`, `A01-` and `A01_0` denote $A_1^+$, $A_1^-$ and $A_1^0$. The signs distinguish partners exchanged by $\eta$. The suffix `_0` marks the fixed boundary. `eta_image` gives the proposed image under $\eta$. `N_image_1` and `N_image_2` give the summands in the proposed action of the duality line. Use the label and theory together to join tables. The legacy minus sign is Unicode U+2212.
* **[boundary-ope.csv](data/boundary-ope.csv)** uses `A01_0` at both ends of the strip in T1 and `A` in T2. It lists one orientation of each pair of heavy strip primaries for each of the four light probes. The component multiplies 1 or i according to the imaginary flag. Average its square divided by V over all rows including selection zeros. For the fourth moment use only allowed rows and divide the mean of x⁴ by the squared mean of x². The normalization of x includes a factor of √2 in T1.
* **[branes.csv](data/branes.csv)** gives the 384 candidates in catalogue version 22. Each row counts once. The position column specifies the action within each orbit. In T1 the pair and its dual form a triple. In T3 the four positions are the generating boundary and its three line images. In T4 and T5 the same orbit label links a pair on one side of gauging to a fixed boundary on the other. The 27 pairs in T4 and 23 in T5 generate 50 triples across the two theories. Together with the 15 triples in T1, 49 individual branes in T2 and 35 quartets in T3, this gives 149 generators. The g column uses the orbit relations. The primary and alternative annulus fits measure sensitivity to the truncation. The gap is the estimated first nonidentity weight on the self strip. The direct vacuum test flag records exclusion of a second vacuum through scalar cutoff 5.2 without using orbit relations. The checked range flag identifies the 78 entries included in Figure 8.
* **[counts.csv](data/counts.csv)** supplies the five cutoffs G, counts through each cutoff, generator counts and pooling weights. The least-squares numerator is the sum over checked branes of weight × (c−1) × (G³−g³)/3. Its denominator is the sum over theories of weight × (c−1)² × G⁵/5. This gives 118.38 and gives 120.89 on omitting T3. The fit has no controlled asymptotic error estimate. The dashed curve in Figure 8 uses the conjectured coefficient 12π².
