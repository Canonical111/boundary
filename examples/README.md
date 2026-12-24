# Evaluate mixed boundary crossing

The [standalone evaluator](c148/audit_engine.py) reconstructs the mixed boundary correlators of two finite C148 models from their weights and signed couplings. It evaluates Virasoro blocks by recursion at arbitrary working precision. No optimization or target lookup occurs. Use the models to see how the residual changes outside the orders used in a fit.

## Reading the saved results

| Model | Probes | Exchanges | Fitted orders | Rows | RMS in fit | RMS over next 8 orders |
|---|---:|---:|---|---:|---:|---:|
| [full56_s3](c148/full56_s3.csv) | 6 | 268 | 0–31 | 5,616 | 1.16 × 10⁻¹⁰ | 1.54 × 10⁻⁵ |
| [full52_s4](c148/full52_s4.csv) | 4 | 372 | 0–87 | 3,344 | 2.08 × 10⁻¹⁰ | 8.34 × 10⁻⁶ |

These fits illustrate the [moment convention](../docs/method.md) in the original boundary reconstruction. The paper’s repeat search uses a separate, smaller three-probe truncation. Each `word` lists four probe indices in order. Symmetry removes dependent rows. See the residuals for [six probes](c148/full56_s3_rows.csv) and [four probes](c148/full52_s4_rows.csv). The higher orders expose errors that the small fitted RMS alone would miss.

## Replay

The numerical example requires Python 3.10 or later and gmpy2 with context manager support. Use a numerical compute environment. From this directory, run

```sh
cd c148
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install 'gmpy2>=2.2'
python3 audit_engine.py full56_s3.json --N 98 --bits 752 --extra 8 --word 1111 --compare full56_s3_rows.csv --quiet
```

Omit `--word` to compare all orderings. The full checks take more work, especially at high precision.

```sh
python3 audit_engine.py full56_s3.json --N 98 --bits 752 --extra 8 --compare full56_s3_rows.csv --quiet
python3 audit_engine.py full52_s4.json --N 181 --bits 1376 --extra 8 --compare full52_s4_rows.csv --quiet
```

The evaluator prints a digest, fitted and higher-order RMS values, and the maximum absolute difference from the saved rows. Comparison uses tolerance $10^{-14}$ on the output rows. Keep Python assertions enabled. `--N` controls recursion depth, `--bits` the working precision and `--extra` the number of additional moment orders.

### Replay results and run times

We ran the three commands above from a clean checkout of `c83f0b4`, using one CPU core per command on an Intel Core i7-10700. The two full replays ran concurrently. The environment used Python 3.14.4, gmpy2 2.3.2, GMP 6.3.0, MPFR 4.2.2 and MPC 1.4.1. Times exclude environment setup.

| Model and selection | Fitted rows | Extra rows | Largest absolute difference from saved rows | Elapsed time |
|---|---:|---:|---:|---:|
| `full56_s3`, word `1111` | 16 | 4 | 0 | 3.47 s |
| `full56_s3`, all words | 5,616 | 1,404 | 0 | 58 min 52 s |
| `full52_s4`, all words | 3,344 | 304 | 0 | 2 h 44 min 50 s |

Zero means that the recomputed residuals matched the saved CSV values after conversion to Python floats. The crossing residuals themselves remain nonzero, as shown in the RMS table above. The four-probe replay takes longer because it uses a deeper recursion, higher precision and more exchanges and moment orders per correlator.

### Which value of K is used?

The evaluator takes `metadata.K` from each model. The top-level `K` records an earlier stage in **both** files. The fitted orders run from 0 through $2K-1$. Symmetry removes some orders for individual correlators.

| Model | Top-level `K` | Active `metadata.K` | Fitted orders | Extra orders in this replay |
|---|---:|---:|---|---|
| `full56_s3` | 17 | 16 | 0–31 | 32–39 |
| `full52_s4` | 48 | 44 | 0–87 | 88–95 |

The model files preserve the original bytes so the published digests can be checked. Use Python’s `json.load` for these inputs. Unused diagnostics may contain `NaN`, which strict JSON parsers reject. The first `n` numbers in `v` are weights. The remaining entries store couplings in first-use order under the sorted-triple convention in `read_model`. The field signs in `anti` determine the phase. Increasing arithmetic precision cannot recover digits absent from the original fit.

## Reconstruct the C148 disk OPE

With the same virtual environment active, return to the repository root and run

```sh
python3 -m pip install numpy scipy
python3 examples/c148/replay_disk.py --all
```

The [frozen block bank](c148/disk_blocks.npz) contains the evaluated open and closed Virasoro blocks for 91 unordered pairs of external fields on eight disks. It is the relevant modulus slice of the `lbh13` bank from the original C148 reconstruction. The 21 external field shapes and dimensions came from the `mlh2` changing-disk scan. At each pair, the solver projects out the modeled open and closed tails and uses the identity contribution to fix the two-point scale. It then takes the median over pairings of each scalar triple. The saved sphere couplings enter only when comparing with the independently reconstructed values. [Reference couplings and eight settings](../data/C148/arc455.csv)

On the same CPU, a clean checkout of `c4d69f8` with NumPy 2.5.5 and SciPy 1.18.1 took 1.28 seconds for all eight settings with one thread. The maximum absolute difference from the stored disk couplings was $2.15\times10^{-9}$. The reference setting alone took 0.39 seconds and reproduced the stored disk couplings to $4.11\times10^{-12}$.

Omit `--all` for the eight-boundary reference setting. Its 455 signs agree with the sphere values and the median absolute difference is about $6.37\times10^{-5}$. The other settings vary the cutoffs, regularization or set of disks. The [comparison of all eight settings](../docs/disk-comparisons.md) reports the largest differences and distinguishes disk replay errors from disk versus sphere discrepancies.

The [spin-six check](c148/positivity/README.md) replays the positivity exclusion for the heavier exchange in the earlier fit. See the [reproducibility guide](../docs/reproduce.md) for the frozen torus checks, repeat search, lattice runs and flow calculations.
