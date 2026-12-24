# Replay the first fitted charge estimate

On December 21, the four-probe boundary fit gave $c\simeq 1.14810345$ when the weak even exchange near $h=18.15$ was omitted. The fit moved the charge, all 23 retained weights and the allowed cubic couplings. It used a model of the heavy contribution with signed corrections. The digits identify that particular conditional fit.

- [Seed for the four-external-weight interpolation](generator/next/starts/r4w114810000.json)
- [Four-probe signed and omitted fits used to seed the release](generator/next/fits/m4dev.jsonl)
- [Four- and three-probe profiles, joint releases and nearby offsets](generator/next/fits/zero32.jsonl)
- [Original output and timings](generator/next/log/directNear4)

In the profiles, `K` counts pairs of derivative orders, `e` is the number of external probes and `v` stores the retained weights followed by the fit coordinates for the ordered vertices. Select `free: true`, `iteration: "simultaneous"`, `e: 4`, `K: 32` and `eps: 1e-12` to read the reference four-probe joint fit. It gives `c = 1.1481034466837203` and weighted score `111.52382168712002`. The weighted score uses the signed-tail model and has no statistical interpretation.

The fixed-charge [rank-one pole diagnostic](generator/next/find_edge.py) searched around $h=18.15$ after projecting out the fitted tangents. Its [saved results](generator/next/fits/edgemass.jsonl) include a negative residue at the nearby trial charge $c=1.1481$. A physical isolated exchange must have nonnegative squared coupling. The test only measures coupling to the probes used at that truncation.

## Run the archived code

From this directory, set up Python 3.12 with NumPy 2.5.5, SciPy 1.18.1, gmpy2 2.3.2 and Clarabel 0.11.1. The build uses a C++17 compiler and the GMP and MPFR headers and libraries bundled with the gmpy2 wheel or installed on the system. The archived driver sets linear algebra threads to one.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.5.5 scipy==1.18.1 gmpy2==2.3.2 clarabel==0.11.1
export PYTHON="$(command -v python)"
cd generator
bash run.sh next/four_light.py 1.1481 table
bash run.sh next/oblique.py generate 1.1481 1,-1,2,-2 5e-6 args4
bash run.sh next/zero.py args4 4 4 32 replay_c148 1e-10,1e-11,1e-12 138 19.68 0 7
```

The first two commands generate about 80 MiB of block arrays in `next/tables/`. The four directional samples took about 24 minutes during the original run. The third command appends new records to `next/fits/replay_c148.jsonl`. Use a new output tag for a second replay. To use the full original probe and derivative-order sweep, run `bash run.sh next/zero.py args4 4 4,3 32,28,24 replay_c148_full`.

The four-probe fit command was checked against the saved block arrays and reproduced all 13 profile and joint-fit charges shared with the archived records exactly. A fresh reduced block generation also passed. To check compilation and code dependencies before generating the full arrays, use the smaller block table below.

```sh
bash run.sh next/jetbank.py starts/r4w114810000.json 4 8 25 256 16 1 0 1 2e-7
```
