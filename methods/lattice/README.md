# Lattice tensor-network calculations

These scripts replay the tensor network renormalization (TNR) trajectories used for the T1–T5 scalar comparison, the fan's order–disorder crossover, and the graph-6 sector test. They start with saved microscopic bond weights and tangent directions. The original graph searches and strip optimization precede these replay inputs.

Use Python 3.11 or later with NumPy and SciPy. Run the following commands from the repository root. Full trajectories and passive measurements can take significant time, memory and disk space. Changes in linear algebra near adaptive rank or convergence thresholds can change late trajectories. The early-step checks use an absolute tolerance of $2\times10^{-6}$.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r methods/lattice/requirements.txt
python methods/lattice/replay.py --work lattice-work check pf5
python methods/lattice/replay.py --work lattice-work check pf6
python methods/lattice/replay.py --work lattice-demo run proj40 --steps 4
```

The two `check` commands compare eigenvalues and transfer operators with explicit small matrices. The short run includes the first variational step. Each full run writes a trajectory and tensor factors under `runs/` in its work directory. Use a fresh directory to repeat a trajectory or retain results from different libraries.

## Microscopic inputs and tuning

The same real symmetric weight $W$ is used for horizontal and vertical nearest neighbors on the square lattice. Normalize $W_{00}=1$. An absent edge has zero weight. For the fan, label the hub 0 and the path 3–1–2–4. The sixth site attaches to 3, 1 or 0 for T2 (C148), T3 (X) or T5 (T), respectively. The reflection of the fan and the last graph exchanges 1 with 2 and 3 with 4. See [the common-label weight matrices](../../data/lattice/seeds.csv).

The five-state engine represents weight orbits of spin reversal in the Fateev–Zamolodchikov labeling. The six-state engine stores the five diagonal ratios followed by the fifteen off-diagonal ratios in lexicographic order. The graph-2 runs vary the eight reflection-even weight orbits and factor the bond matrix in parity sectors. The `near28` crossover starts with all bonds present.

Eigenfactorization of $W=VV^T$ gives the site tensor $A_{ijkl}=\sum_s V_{si}V_{sj}V_{sk}V_{sl}$. The coarse-graining uses a local entanglement filter, a variational octagon contraction, and alternating square-lattice orientations. Each half-step multiplies length by $\sqrt 2$. The first three steps skip the variational fit and entanglement filter while retaining the bond cap. At later steps, tangent directions are transported through the fit. From the first correction step onward, every second half-step updates the tensor toward stationarity of the periodic vacuum Casimir amplitude. The graph-2 update includes nonlinear mixing in the three lowest relevant directions. The scale-dependent corrections and finite bond caps limit what the passive scalar, spin, twist and response measurements establish about convergence for fixed microscopic weights.

The [frozen inputs](inputs.json) retain the original bond ratios, starting tangent matrix, bond cap, first correction step, filter and solver choices, damping, and early reference values. The `source` field records the original run path as provenance. The source imports are dependency subsets of the original `pf5-tnr` and `pf6-tnr` trees. `replay.py` isolates their working directories and `summaries.py` applies the paper's readout choices to completed runs.

| Candidate | Trajectory | Main readout |
|---|---|---|
| T1 (C117) | `proj40`, `proj48` | Average of two delayed intercepts. Fit gaps independently over half-steps 12–32 with powers 0.41, 0.82 and an alternating correction. The central value is the median across four cylinder estimators on the two runs. |
| T1 crossover | `near28` | Compare the lowest periodic odd and projected twisted levels at even half-steps 4–50. |
| T2 (C148) | `h9`, `b9` | Average the late tilted medians at bond caps 24 and 28. The bootstrap charge selected the branch before the scalar comparison. |
| T3 (X) | `xhard28`, `h6` | Use step 20 and rank 156 of `xhard28` for dimensions. Use late `h6` responses for the held-out fusion test. |
| T4 and T5 | `g2l24`, `g2l28` | Joint torus measurement in four sectors. Use periodic even plus periodic odd for T5 (`T`) and periodic even plus projected twist for T4 (`T_gauged`). Form medians at the four late steps of each trajectory. |

The phase of a tilted transfer eigenvalue gives spin modulo five. The central charge comes from finite-size differences of vacuum log eigenvalue densities. The three-shape estimator compares squared circumferences 4, 8 and 10 on the same tensor and cancels the leading fourfold anisotropy term. The response analyses compare finite-cylinder matrix elements in frames normalized by vacuum-state transitions.

## Reproduce the scalar comparison

The commands below write scalar tables under `lattice-work/results/`. The commands retain the original run keys. Use `companion_key` and rank `i` in [the lattice comparison](../../data/lattice_comparison.csv) to match their outputs to the manuscript numbers.

### Five-state fan

```sh
replay() { python methods/lattice/replay.py --work lattice-work "$@"; }
replay run proj40
replay run proj48
replay fan proj40 delayed $(seq 9 32) --rank 184
replay fan proj48 delayed $(seq 9 32) --rank 200 --second-rank 2304
replay fan proj40 geometry 17 18 21 22 25 26 29 30 --rank 170 --second-rank 252
replay fan proj48 geometry 17 18 21 22 25 26 29 30 --rank 182 --second-rank 270
replay summary C117
```

The delayed readout expands the prior tensor's transfer operator by one half-step, keeping the correction measured on the corresponding RG trajectory when extracting the intercept. To evaluate the order–disorder trajectory and relative OPE signs, run the following.

```sh
replay run near28
replay fan near28 seam $(seq 4 2 50)
replay fan proj48 response 32 --rank 174 --second-rank 252
replay summary C117
```

The seam files contain the `O` and `T` arrays for ordinary odd fields and invariant twisted fields. The second summary call checks response signs if the final-size readout is present. For each even insertion, the product with the response of the lightest odd scalar cancels its arbitrary phase. The [archived bootstrap sign columns](../../data/lattice/C117/relative_signs.csv) specify the nontrivial comparisons, and the generated file records 42 individual tests. To evaluate tilted spin-resolved spectra on the same tensors, use `replay fan proj48 tilted 28 32 --rank 174 --second-rank 252`.

### Six-state graphs

Use the `replay` helper defined above.

```sh
for tag in h9 b9; do
    replay run "$tag"
    replay measure "$tag"
done
replay summary C148

replay run h6
replay run xhard28
replay measure xhard28 --step 20
replay summary X

for tag in g2l24 g2l28 g2s24 g2s28 g2s32 g2b24; do
    replay run "$tag"
    replay measure "$tag"
done
replay summary T
```

For X, `summary` assigns line sectors using triples with at least two of the five lightest fields. It compares 300 held-out triples against the frozen assignment. Its AUC is the fraction of pairwise comparisons for which the allowed response has larger magnitude, counting a tie as half. For graph 2, the `g2s*` and `g2b24` trajectories supply bond-cap and alternate-tuning checks. The periodic and projected twisted data come from one set of tensors, with the same shared invariant scalar levels in the parent and gauged estimates.
