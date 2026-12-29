# From boundary crossing to a bulk test

Consider a conformal boundary of a two-dimensional CFT. A boundary primary $\phi_i$ has one weight $h_i$ under the preserved Virasoro algebra. A bulk primary $\Phi$ has weights $(h_\Phi,\bar h_\Phi)$, dimension $\Delta_\Phi=h_\Phi+\bar h_\Phi$ and spin $J_\Phi=h_\Phi-\bar h_\Phi$. They share a central charge $c$. We work in a unit two-point basis and use $0$ for the identity. Blocks below absorb the channel prefactors.

| Geometry | Observable | Information sought |
|---|---|---|
| Disk | Four boundary fields | $c$, boundary weights and ordered cubic coefficients |
| Disk | One bulk and two boundary fields | Candidate $(\Delta,J)$ and relative bulk-to-boundary coefficients |
| Disk | Two bulk and one boundary field | Coupling scales and bulk OPE coefficients |
| Annulus | Partition function | Scalar dimensions and products of boundary state overlaps |
| Torus | Partition function | Modular consistency of the bulk spectrum, including spin |
| Sphere | Four bulk fields | Consistency of dimensions and bulk OPE coefficients |

The first four constraints can supply data. To use the last two as predictions, freeze the inputs before looking at those equations. A subsequent joint fit tests compatibility with its fitted constraints. Keep a separate record of what was withheld.

## 1. Find boundary data

Start with one elementary boundary $a$ and a few Hermitian probes. Write $c^a_{ijp}$ for the ordered boundary three-point coefficient. For four probes in cyclic order $i,j,k,l$ with cross ratio $0<z<1$ impose

$$
\sum_p c^a_{ijp}c^a_{klp}\,\mathcal F_p^{ijkl}(z)
=
\sum_p c^a_{lip}c^a_{jkp}\,\mathcal F_p^{lijk}(1-z).
$$

The sum is over Virasoro primaries. Each block includes descendants, so even the vacuum block carries information about $c$. Set $c^a_{ij0}=\delta_{ij}$ and share each coefficient across all correlators. Cyclic permutations preserve it. Reversal complex conjugates it. For two reflection-even probes an odd exchange can have a purely imaginary antisymmetric coefficient. Reflection symmetry and an internal sign symmetry impose different conditions.

### One practical search sequence

1. **Start small.** Sample trial charges and low weights. Fit all independent ordered four-point functions of two probes at each trial charge. Keep several distinct low spectra. A good fit to a single correlator can leave the mixed couplings undetermined.
2. **Represent the heavy contribution.** One initialization places trial exchanges on a mesh. For each trial weight the matrix of products $c^a_{ijp}(c^a_{klp})^*$, indexed by pairs of probes, is positive semidefinite. At fixed dimensions the crossing rows are linear in these matrices. Minimize their residuals subject to positivity, then factor the matrices into vectors. A rank greater than one requires multiple vectors. Treat the resulting heavy exchanges as a finite approximation to the tail. Their individual positions can be unstable.
3. **Refine jointly.** Release the weights and couplings, promote a resolved exchange to a new external probe and release $c$. An exchange promoted to a probe must use its old couplings in the new equations. Increase both the number of moments and the flexibility of the heavy tail. Some searches start directly with finite exchanges and skip the mesh.
4. **Follow a family.** Linearize the normalized residuals with respect to all adjustable parameters. Project out changes that can be absorbed by the other fit parameters using a damped singular value decomposition. Follow a direction in the low weights and $c$ with a small residual change. Predict a short step in either direction, hold one mobile coordinate fixed and refit the others. Switch coordinates near a turn in $c$. Repeat with different tail sizes and starting points. A turn of a truncated fit need not isolate a theory.
5. **Test predictions.** Withhold higher moments, entire orderings or an external probe. Once a test helps choose a fit, reserve different data for validation. To find another boundary $b$, introduce fields that change $a$ into $b$ and back. The crossed channel of their alternating four-point function predicts the $bb$ spectrum. Compare a separate fit on $b$ and repeat in reverse before imposing a joint fit.

### How the paper counted recurring charges

The repeat search used 32 batches of 4,096 starts on reflection-invariant boundaries with no relevant operator. It began with six ordered correlators of two reflection-even probes. Promoting a third even field gave 21 correlators. The final truncation used 49 nonidentity exchanges through Taylor order 23 at $z=1/2$.

Fits entered the count if the RMS was below $10^{-6}$, the final charge shift was below $10^{-4}$ and neither the charge nor a probe weight reached a parameter bound. Each charge window had width $2\times 10^{-5}$ (0.00002). Each batch counted at most once per window.

| Charge window | Batches out of 32 |
|---|---:|
| 1.117525 | 32 |
| 8/7 | 31 |
| 1.148103 | 19 |
| 81/70 | 12 |
| 1.162078 | 29 |
| 1.171355 | 15 |

Of the [678 accepted fits](../data/prl-v2/line-fits.csv), 571 lie in the range of Figure 2, which uses bins of width 0.0001. The [ranked windows](../data/prl-v2/line-windows.csv) count distinct batches within 0.00002. The peak near 1.171355 is compatible with both T4 and T5.

The [search replay](../examples/search/README.md) includes the original optimizer and a fast reconstruction of the published windows from the saved promoted fits. The comparison charges were known when the repeat was designed. The optimizer did not target them. One batch can contribute to several windows. These frequencies describe recurrence under that search procedure.

### Reading a finite fit

The [T2 (C148) audit](../examples/c148/audit_engine.py) illustrates the residual convention. For moment order $m$, call the two channel sums $s_m,t_m$. The channel swap contributes $(-1)^m$. Let $v_m$ be the vacuum moment with all four external weights replaced by their mean. The reported RMS averages the squares of the independent rows

$$
r_m=\frac{s_m-(-1)^m t_m}{\sqrt{1+v_m^2}}.
$$

This convention weights the equations. It supplies no statistical interpretation. In the saved models $K$ counts pairs of moment orders from $0$ through $2K-1$.

## 2. Infer bulk dimensions from the disk

Let $B^a_{\Phi p}$ multiply $\phi_p$ in the bulk-to-boundary expansion of $\Phi$ with the distance dependence factored out. In particular, $B^a_{\Phi0}$ is the normalized one-point coefficient. With $\Phi$ at the center and the probes separated by angle $\theta$, consistency of the two boundary orderings requires

$$
\sum_p B^a_{\Phi p}\left[
 c^a_{ijp}\mathcal V_p^{ij}(\theta)
 -(-1)^{J_\Phi}c^a_{jip}\mathcal V_p^{ji}(2\pi-\theta)
\right]=0 .
$$

Here $\mathcal V$ is the chiral block on the doubled disk. Fix an integer spin and a trial dimension. The equations for all probe pairs and angular moments are homogeneous and linear in $B^a_{\Phi p}$. Fix a nonzero normalization or search for a small singular value to avoid the trivial zero solution. Look for minima stable under changing the cutoff, probe set and boundary. A boundary with vanishing couplings can miss an entire field.

With two bulk insertions $\Phi_1,\Phi_2$ and one boundary primary $\phi_k$, compare the bulk OPE with the two bulk-to-boundary expansions,

$$
\sum_\Phi C_{12\Phi} B^a_{\Phi k}\,\mathcal W^{\rm bulk}_\Phi
=
\sum_{p,q} B^a_{\Phi_1p}B^a_{\Phi_2q}c^a_{pqk}\,\mathcal W^{\rm bdy}_{pq}.
$$

The two $\mathcal W$ are the corresponding disk blocks. The couplings $C_{12\Phi}$ are bulk three-point coefficients in the two-point convention above. The two channels have different dependence on the scale of $B$. Once these scales and the dimensions are fixed, solve linearly for the visible bulk couplings. Compare different choices of $a$ and $k$.

## 3. Constrain scalar overlaps with the annulus

Quantize on an interval with ends $a,b$, or propagate between the two boundary states on a circle. With $\tau$ equal to $i$ times the Euclidean time period divided by twice the strip width, the Cardy condition is

$$
\sum_h n_h^{ab}\chi_h(\tau)
=
g_a g_b\sum_{\Phi:J_\Phi=0}
(B^a_{\Phi0})^* B^b_{\Phi0}\,\chi_{\Delta_\Phi/2}(-1/\tau).
$$

Here $n_h^{ab}$ is the open-channel multiplicity and $\chi_h$ the irreducible Virasoro character. The vacuum overlap is $g_a$, with $B^a_{\mathbf 1,0}=1$. At $a=b$ the annulus sees squared overlaps summed over degenerate scalars. Mixed ends constrain their relative signs or phases. Recovering couplings to nonidentity boundary primaries requires more observables.

## 4. Check the bulk predictions

For a torus with complex modulus $\tau$ in the upper half-plane, sum over all primaries with multiplicities. In a bosonic theory integer spin gives invariance under $\tau\mapsto\tau+1$. Test the other generator,

$$
Z(\tau)=\sum_\Phi \chi_{h_\Phi}(\tau)\overline{\chi_{\bar h_\Phi}(\tau)}
= Z(-1/\tau).
$$

For four bulk scalar probes use $z,\bar z$ for the two cross ratios. Write $\mathcal G$ for the product of the holomorphic and antiholomorphic Virasoro blocks. In a real orthonormal basis the sphere equation is

$$
\sum_\Phi C_{12\Phi}C_{\Phi34}\,\mathcal G_\Phi^{1234}(z,\bar z)
=
\sum_\Phi C_{23\Phi}C_{\Phi41}\,\mathcal G_\Phi^{2341}(1-z,1-\bar z).
$$

For complex fields, contract exchanged indices with the inverse two-point metric. Compare both typical and worst residuals as the exchange cutoff changes. The [T2 (C148) checks](../data/C148/closed_surfaces.csv) distinguish predictions from fitted equations. A small residual at a finite set of points leaves open whether a common discrete positive spectrum completes all channels.

## Further reading

* [Lewellen on sewing constraints](https://doi.org/10.1016/0550-3213(92)90370-Q) and [disk sewing equations](https://arxiv.org/abs/2506.19817), especially Eqs. (2.17), (2.19) and (2.23).
* [Bootstrapping boundaries and branes](https://arxiv.org/abs/2112.00750) for the annulus and boundary overlaps.
* [Gliozzi](https://arxiv.org/abs/1307.3111), [Niarchos and collaborators](https://arxiv.org/abs/2306.15730) and [Laio and collaborators](https://arxiv.org/abs/2206.05193) for related approaches to truncation, fitting and search.
