# One-command reproduction of the primary scan

This package has no target values or spectral data. Choose a new output directory. With Python 3.12 and the packages and native libraries described in [START.md](START.md), run

```sh
python -IBu replicate.py output -j 8
```

The same command resumes interrupted work. The two-probe and three-probe fits need hours of CPU time. The primary run consists of 32 batches of 4096 attempts. Each batch retains up to 64 to fit with three probes. The output is a ranked list of every charge interval supported by at least three batches in `output/list/p0.csv`. The table `output/list/all.csv` includes every promoted attempt. Do not compare with named theories until `output/list/FROZEN.json` exists.

To run a short smoke test in its own directory, use

```sh
python -B blind/check.py
python -IBu replicate.py smoke -j 4 --demo
```

One batch cannot pass a three-vote threshold. The empty list in this test is expected. All data needed for a new scan are in the archive. If you also want the two additional control distributions, follow [START.md](START.md) instead. The wrapper calls the same frozen numerical code, uses only the primary stream and stops before those controls. Its manifest records the shorter batch plan. The main catalogue data use the same integer seeds.

The source of the random ensemble, the promotion rule and all optimization schedules is [search.py](blind/search.py). The [protocol](blind/protocol.md) specifies how independent fitted returns are counted. The modular bootstrap, reference spectra and higher-moment extrapolations play no role here.
