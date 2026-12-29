# Further checks of the seventeen spectra

These tables extend the [paper tables](../README.md) with follow-up measurements. Use the v2 numbering throughout. A bare integer in the theory or rival columns of the fixed-matrix table is the corresponding T number.

## Lowest observed twist

[First twist by absolute spin](first-twists-by-spin.csv) compares the lowest listed Δ − |J| to θ = (c − 1)/12. The common spectrum is the one used in the comparison across the catalogue. The main column includes longer spectra for T1 and T2. A blank in the common column means it did not reach that spin.

All listed minima exceed θ. T8 comes closest with a ratio of about 1.071. Some disk searches imposed a twist floor of 0.007. A finite list cannot determine the infimum at arbitrarily large spin or rule out an unseen operator. The [conditional higher-spin results](../data/first-twists.csv) for T1 and T2 use separate inputs. In particular the earlier T1 intervals above spin 20 have a known conflict with the later spacing spectrum, as explained in the [data guide](../README.md#lowest-twist-at-fixed-spin).

## Lattice comparisons

The [projected lattice summary](lattice-audit.csv) and [415 individual comparisons](lattice-levels.csv) include all seventeen targets. The source column joins to the [calculation IDs](../data/catalogue.csv). A weight label identifies a calculation. A parent and its gauged spectrum can reuse lattice energies. The 415 comparisons include 70 shared positions. They should not be counted as independent observations.

The score `mae11` uses scalar ranks 6–8 and the first eight positive spin-one levels, including descendants. The rival column gives the closest alternative among the other candidates. The higher-primary columns leave out the first eight scalars and descendants. The last columns of the summary compare fixed microscopic weights on finite cylinders, either directly or after extrapolation in 1/L². These protocols differ from the five-model comparison in Table S2.

[Fixed-matrix tests](fixed-matrices.csv) retain alternative tunings, all measured bond dimensions χ and effective circumferences R. The `archive` columns use the original weights. The `extended` columns use the common tuning protocol at χ = 32. Compare scalar ranks 1–5 and 7–11 separately. The OPE error is a relative norm for five fields. The rival rank measures how well the target compares with competing assignments.

Accuracy depends on scale. For example, at χ = 36 the extended T11 and T12 three-point discrepancies grow from about 6.7% and 5.3% at R = 64 to 19.4% and 15.3% at R = 128. T8 and T15 can resemble other spectra at larger size. Higher scalars in T6 and T9 also show discrepancies. The projected matches alone cannot establish criticality of a fixed microscopic Hamiltonian.
