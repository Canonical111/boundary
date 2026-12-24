# December 21 finite-sum crossing checks

The evening runs represented the entire truncated boundary sum by explicit Virasoro primary exchanges. The low data were initialized from earlier fits. The optimization then varied dimensions and allowed couplings under the chosen reflection parities, number of exchanges, and search bounds. The table compares matched 62-exchange, three-probe fits through derivative order 33.

| Saved fit | Model | Independently evaluated fitted RMS |
|---|---|---:|
| `solid_orb` | Known orbit boundary at $c=8/7$ | $9.19\times10^{-10}$ |
| `solid_fix` | Candidate branch at $c=8/7$ | $4.48\times10^{-7}$ |
| `solid_edge` | Candidate branch at the conditional charge $c_0=1.1481034466948683$ | $3.27\times10^{-9}$ |

The `omit_` models leave out orders 14 and 15 during fitting. The RMS on those two orders is $2.37\times10^{-9}$ for the known boundary, $1.04\times10^{-6}$ for the candidate at $8/7$, and $6.31\times10^{-9}$ for the candidate at $c_0$. The one [four-probe fit](generator/finite/fits/more_edge4n102k16w100f0s303.json) evaluated at $c_0$ gives RMS $2.84\times10^{-8}$ through order 31. The [continuation log](generator/finite/check/from87_fix3n62k17w100_moves.csv) and [final fit](generator/finite/fits/from87_fix3n62k17w100.json) record a separate calculation that released the candidate charge from $8/7$ and reached $1.1482318442$. This gives evidence for the higher-charge branch without fixing the charge to the earlier estimate. [Original replay summary](generator/finite/results/replays.csv)

## Evaluate the saved fits

Run from the discovery directory with Python and `gmpy2>=2.2`, keeping assertions enabled.

```sh
cd generator/finite
tag=solid_edge3n62k17w100f0s303
python3 -B standalone.py "fits/$tag.json" --N 90 --bits 656 --word 1313 \
    --compare "check/${tag}_rows.csv" --quiet
```

All eight saved models reproduced their archived residual rows exactly in the recorded environment. The [original multiprecision evaluator](generator/finite/standalone.py) reconstructs the independent crossing rows from the model’s dimensions and ordered cubic coefficients. It reports the largest difference from the saved rows and checks an absolute tolerance of $10^{-14}$. Omit `--word 1313` to evaluate every ordering and report the full RMS. For four probes use `tag=more_edge4n102k16w100f0s303` and `--N 91`. The [input models](generator/finite/fits/) and [reference residuals](generator/finite/check/) are the original files from the December 21 checkpoint.

These commands start from the fitted models. The original finite-sum optimizer used additional interpolation tables from the research workspace. The follow-up annulus calculations use a separate set of saved crossing inputs. [Annulus checkpoint](ANNULUS.md)
