# Reproduce the boundary crossing scan

This is the source bundle for the paper’s repeat search with two and then three boundary probes. The primary run starts 32 batches of 4,096 random trials and ranks charge windows by the number of independent batches that support them. The program generates its initial weights and couplings from integer seeds. Its only numerical constraints are ordered boundary crossing and the parametrization described in the [scan protocol](blind/protocol.md).

## Set up the environment

The recorded environment is arm64 macOS with Python 3.12, Apple Clang and Accelerate. The native code uses a C++17 compiler, BLAS, LAPACK, GMP and MPFR. It uses the GMP and MPFR headers and libraries from the `gmpy2` wheel when available. Builds on other platforms may require system development packages.

From the repository root, run

```sh
cd examples/search
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
shasum -a 256 -c SHA256SUMS
python -B blind/check.py
```

The check compiles the numerical kernels, compares two block evaluations, and tests the residuals and Jacobians on synthetic two- and three-probe inputs. Keep Python assertions enabled for all commands. Compiled kernels are cached under `blind/.build/`.

## Replay the ranked windows

```sh
python -B replay_catalogue.py
```

This applies the original charge ranking algorithm to the [frozen promotion ledger](../../data/search/promoted_fits.csv). It recomputes the stability screen and checks the regenerated windows byte for byte against the [saved catalogue](../../data/search/windows.csv).

## Run the search

```sh
python -IBu replicate.py /tmp/boundary-search-demo --demo -j 4
```

The demo has one batch of 128 trials and promotes up to three fits. Successful execution creates a sealed trial directory and a frozen catalogue. The ranked list is empty because a window needs votes from at least three batches.

```sh
python -IBu replicate.py /tmp/boundary-search-primary -j 8
```

The primary search uses 131,072 attempts and requires substantial CPU time. Use a fresh output directory for each run. To resume an interrupted run, pass the same output directory and use the same code and environment. The full primary run writes `list/p0.csv` with the ranked windows, `list/all.csv` with all promoted fits, and `list/FROZEN.json` with the output checksums. Compare the windows with the [saved primary catalogue](../../data/search/windows.csv). The [fourth-probe tests](../../data/search/fourth_probe.csv) were performed separately, after ranking. Numerical libraries and hardware can affect fit trajectories.

The original [run notes](RUN.md) and [setup notes](START.md) describe the auxiliary control populations and how to evaluate a selected fit with [plain.py](plain.py). The original research bundle was `letter-boundary/data/run-the-scan.zip`, SHA-256 `875949dee93f010023c16e8958b91405a609e6bf99f569722863d3c9f1c1b625`. Its source files and checksum list are preserved byte for byte.
