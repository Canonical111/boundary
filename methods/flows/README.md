# Reproduce the perturbative flow estimates

The run names use C117 for T1 and C148 for T2. Run the nominal first branch for C148 and for the five-state parafermion (PF5) and its charge conjugation orbifold. The replay starts with the saved quadratic and cubic beta function coefficients. It solves for the fixed points, evaluates their spectra and integrates the charge along the selected RG trajectories. It checks the results against the [C148 tables](../../data/flows/C148_to_PF5C/) and [PF5 tables](../../data/flows/PF5/).

From the repository root, with Python, NumPy and SciPy installed, run

```sh
python3 -B methods/flows/replay.py
```

The recorded environment was Python 3.12 with NumPy 2.5.5 and SciPy 1.18.1. Keep assertions enabled. The comparison uses an absolute tolerance of $10^{-9}$ on the available saved roots, charges and dimensions. This is a numerical replay tolerance. The precision of the physical estimates also depends on the perturbative truncation and the finite renormalization prescription.

| Calculation | Quadratic $c_{\mathrm{IR}}$ | Cubic $c_{\mathrm{IR}}$ | Cubic charge metric in this replay |
| --- | ---: | ---: | --- |
| T2 toward PF5/C | 1.146062402 | 1.146007125 | Linear correction |
| PF5 and PF5/C toward T1 | 1.106733282 | 1.119257236 | Flat |

The first four C148 branch 1 dimensions differ from the corresponding PF5/C dimensions by at most 0.002804. The PF5/C cubic twist estimates are 0.088110, 0.223645, 0.892195, 1.271891 and 1.876696. The fifth is about 0.184 above the C117 bootstrap value.

## Conventions and inputs

For source coordinates $x_i=\pi g_i$ and RG time increasing with length, the retained beta functions are

$$
F_l(x)=(2-d_l)x_l-\sum_{ij}C_{lij}x_ix_j+\sum_{ijk}B^l_{ijk}x_ix_jx_k.
$$

NPZ indices start at zero and the first index of each tensor is the output. The sums use ordered indices. In the cubic tensor the remaining three indices are symmetric. At a fixed point the dimensions are the eigenvalues of $2I-\partial F/\partial x$. For the PF5 odd and orbifold twisted sectors, take one derivative in an odd or twisted source at zero source, along the same invariant flow. Its dimension matrix is $\operatorname{diag}(d)+2C\,x-3B[x,x]$.

For C148, both fixed point solves start from the positive seed of the original quadratic study. For PF5, the quadratic seed is the positive choice in the three least relevant even coordinates. The cubic root is obtained by pseudo-arclength continuation from zero to unit coefficient on the cubic tensor. The charge integral uses $6 F^\mathsf{T}G(x)F$ along the trajectory between the zeros, with $G=I$ or $G=I+G_1 x$. The code integrates backwards from a displacement of $10^{-7}$ along the attractive IR eigendirection. The C148 quadratic charge uses its gradient-flow expression $c_{\mathrm{UV}}-\sum_i(2-d_i)x_i^2$.

| Frozen file | Contents and origin in the research workspace |
| --- | --- |
| [c148.npz](c148.npz) | `c`, `d`, `C`, `B` and `G1` from `rg-coupled/beta.npz`, plus the first seed from `rg-bulk/other_roots.csv`. The nominal cubic tensor includes the fitted exchange families with $\Delta<5$. |
| [pf5.npz](pf5.npz) | `c`, `d`, `C` and `B` from `rg-sub87/cubic/beta.npz`, ordered as seven even fields and five odd fields. The replay recomputes the even metric, including the finite part at resonant entries. |
| [pf5_twisted.npz](pf5_twisted.npz) | `d`, `C`, `B` and `even` from `rg-sub87/twisted/mixed.npz`. The matrices use the five twisted fields and the same seven even background sources as the parent. |

The tensors use the closest-pair region $W=\{|z|\le1,\operatorname{Re}z\le1/2\}$ and the radius $H^2=1-\operatorname{Re}z+|z|^2$. The cubic prescription symmetrizes the finite part of the integral of the connected four-point function weighted by $H^{-\alpha}/\pi$, with $\alpha=4-d_i-d_j-d_k+d_l$. Subtract $2\sum_m C_{ijm}C_{mkl}/(2+d_m-d_i-d_j)$ over the retained sources. Combine a retained leading power $p=2+d_m-d_i-d_j$ on the inner disk of radius $R$ with its counterterm before taking any limit. The resulting factor is $2(R^p-1)/p$, with limit $2\log R$ at resonance. The C148 replay starts from the saved outputs of this integration.

## Rebuild the PF5 and orbifold coefficients

With SymPy installed in the same environment, run from the repository root

```sh
python3 -B methods/flows/check_pf5_coefficients.py
```

The command constructs the parent parafermion and mixed orbifold four-point functions and checks their coefficients against the two saved PF5 tensors. It uses the original [parent](pf5_source/cubic/) and [mixed twist](pf5_source/twisted/) Knizhnik–Zamolodchikov block and quadrature code from `rg-sub87/`. The parent series uses order 66, the mixed series order 62, and both use inner radius 0.35. The maximum absolute coefficient difference allowed by this check is $10^{-10}$. The results do not depend on the IR fit targets.
