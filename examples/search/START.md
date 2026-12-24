# Discover Virasoro crossing peaks from random starts

This distribution contains numerical source code only. It needs no initial model, target list, spectrum file, fit checkpoint or training data. The charge is a variable in the blocks. The crossing system is one-dimensional. There is no torus or annulus equation in this calculation.

## Quick start

Use Python 3.12 with a C++17 compiler and a working BLAS and LAPACK installation. The tested host is arm64 macOS with Apple clang, Accelerate and the MPFR/GMP libraries and headers from the gmpy2 wheel. Other environments may need the system development libraries. Install the Python requirements in a virtual environment. The two optional packages mpmath and Matplotlib are only needed for extended checks and figures in the full research directory.

Run from the directory containing this file.

```sh
python -m pip install -r requirements.txt
python -B blind/check.py
python -IBu blind/run.py test-run --demo -j 4
```

The demo is a small pipeline test. It cannot establish recurrence. A single full batch uses `python -IBu blind/run.py batch-run --block 0 0 -j 4`. For the complete experiment, start with a new directory and run the following.

```sh
python -IBu blind/run.py run --all -j 8
python -IBu blind/signals.py run list
```

The full experiment requires substantial CPU time. Reduce the worker count if desired. Rerunning the same command after interruption uses its own checkpoints. The pre-run manifest fixes the source, dependencies, start indices and budget. Exact fit trajectories can change across hardware or numerical libraries. The recurrence screen is designed for comparisons across independent groups of starts.

Read [the protocol](blind/protocol.md) for all thresholds. The main catalogue `list/p0.csv` ranks peaks by independent batch support and reports median charge and probe predictions. The alternate starting distributions are listed separately in `list/p1.csv` and `list/p2.csv`. The promotion ledger is `list/all.csv`. All start records and fitted tensors of promoted candidates are compressed in the run directory. Seal the list before comparing with any theories.

An exemplar label is population, batch and index. In the path of a triple file the index is padded to five digits. Set FILE to any one of these files and independently recalculate the training RMS and the next four orders in plain Python.

```sh
python -IB plain.py "$FILE" --level 60 --bits 640
```

An optional low-weight experiment relaxes the stability floor while retaining the same ranking rule. It has separate random streams and does not contribute to the main vote count.

```sh
python -IB broaden.py
python -IBu broad/run.py low-run --all -j 8
python -IBu broad/signals.py low-run low-list
```

A peak is evidence from finite crossing fits on an assumed type of boundary. It can be a truncation artifact or part of a family. It is not a certificate of a consistent two-dimensional CFT.
