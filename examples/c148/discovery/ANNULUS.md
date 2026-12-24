# December 21 annulus checkpoint

The evening calculation tested the boundary spectra obtained from finite-sum crossing against the annulus partition function. It counted each listed boundary primary once, including reflection-odd states, and allowed nonnegative unresolved weight above the recorded open-channel threshold. In the closed channel the vacuum coefficient and the coupled bulk scalar weights were free. The first charge below was fixed from the earlier conditional crossing fit.

| Fixed charge | Probes | Listed boundary levels | Relative residual through order 55 |
|---|---:|---:|---:|
| 1.1481034466948683 | 4 | 25 | $1.74\times10^{-15}$ |
| 1.1481 | 4 | 25 | $2.80\times10^{-15}$ |
| 1.15 | 4 | 26 | $3.97\times10^{-3}$ |
| 1.15375 | 3 | 26 | $1.79\times10^{-15}$ |

The saved crossing models and positive completions preserve all four comparisons. The boundary dimensions and selected couplings identify the reference candidate. Other completions also fit the finite moment data. These tests leave bulk discreteness and the choice of a unique charge open. [Crossing inputs](generator/finite/annulus/spectra/) · [Positive completions](generator/finite/annulus/positive/) · [Boundary dimensions](generator/finite/annulus/tables/candidate_dimensions.csv) · [Selected couplings](generator/finite/annulus/tables/candidate_couplings.csv)

## Rerun the numerical completions

From this directory, with NumPy, SciPy and gmpy2 installed, run the original nonnegative least-squares code on the saved crossing models.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B generator/finite/thermal.py n25e4d31_core_c0,n25e4d31_core_1p1481 25 55:3 0 0 .002
OPENBLAS_NUM_THREADS=1 python3 -B generator/finite/thermal.py n26e4d31_core_1p15,n26e3d33_core_1p15375 26 55:3 0 0 .002
```

This replays the finite moment fit with inverse temperature 3 and closed-channel grid step 0.002. The original scripts and their imported annulus routines retain their historical directory layout. The four reference residuals were reproduced from these inputs with Python 3.12. Last digits can depend on the numerical libraries.

## Verify the conditional exclusions

From the same directory, run the original interval-arithmetic checker with Python assertions enabled. It requires only the standard library and verifies the reference spectrum digest as well as each sign certificate.

```sh
python3 -B generator/finite/annulus/check_certificate.py generator/finite/annulus/witness/*.json
```

At the first charge, two certificates exclude an additional unit-multiplicity primary in $17\le h\le19.5$, conditional on the 25 levels and their recorded tolerances. The third certificate excludes a specified 24-level prefix at $c=1.15$ over its own tolerances. The certificates allow further nonnegative open weight from $h=10.3$. The high residual in the finite fit and the continuous exclusion concern specific proposed spectra.

The selected models, numerical completions, certificates and checker match the December 21 finite-sum checkpoint. The crossing fits are supplied here as inputs to the annulus test.
