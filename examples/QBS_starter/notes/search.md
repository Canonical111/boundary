# Implementation ideas for a short run

## A cheap hybrid pilot

The action code uses the paper's unitary V_nu coordinates. In a finite matrix algebra choose a centered Hermitian basis X_r and write
\[
 E_{ij}=\rho_{ji}1+\sum_r (D_r)_{ji}X_r.
\]
Here D_r is the Hermitian trace-dual coefficient matrix, so Tr(D_r)=0 and Tr(D_r X_s)=δ_rs. Expand X_r Ω in S-fixed packet columns u_k with real coefficients A_{kr}^{ha}, where h is a dictionary weight and a indexes copies. In the action coordinates S f(p)=exp(-πQp) conjugate(f(-p)). The packet basis need not be orthogonal. Include real even and imaginary odd profiles times exp(-πQp/2), then check their actual Gram matrices. Avoid a one-parity, tracial-only search.

For fixed ρ and h grid lift the variables to real positive semidefinite matrices
\[
 G_h[kr,ls]=\sum_a A^{ha}_{kr}A^{ha}_{ls}.
\]
The Gram equations read
\[
 \sum_{h,k,l}G_h[kr,ls]\langle u_k^h,u_l^h\rangle=\operatorname{Tr}(\rho X_rX_s).
\]
The nonvacuum correction to K_{ia,jb} reads
\[
 \sum_{h,k,l,r,s}(D_r)_{ab}(D_s)_{ji}\,
 G_h[kr,ls] B^h_{kl},\quad
 B^h_{kl}=\langle Ju^h_k|\mathbb P_{\nu(h)}^*|u^h_l\rangle .
\]
The vacuum part is ρ_{ji}ρ_{ab} I. Both equations are linear in the lifted variables. For a finite tower, form the frame at the largest size, restrict to older levels by summing the spectator index, and preserve the useful older inputs. Alternatively extend a good frame. Compare whitened Choi matrices using the inverse square root of the vacuum part. Record minimum eigenvalues and Hermiticity before any projection.

For a small grid use an SDP solver if available, alternating projections, or a low-rank factorization with scipy.optimize.least_squares. A useful loss includes Gram errors, the negative part of the Choi eigenvalues, graph coverage and old-input leakage. Test a new grid point where the residual is most sensitive, then release the supported weights off-grid. A trace penalty can be constant under the Gram equations. Check the effect of any sparsity prior by changing it. The numerical rank of G_h is a trial copy count for the sampled frame. Extra equivalent copies may be invisible or required at larger size.

If using a free symmetric weight matrix H on an auxiliary multiplicity space, replace Θ_ν(p) in (6.7) by the function of H with scalar value s_b(p+sqrt(h-δ))s_b(p-sqrt(h-δ)). This tests free labels at fixed rank. Diagonalizing H just rotates the frame. Count this as one hybrid method.

## Two ways to catch false positives

One can put every centered trial vector at high modular momentum. For normalized S-real v supported on |p|≥L one has ||D^{1/4}v||² ≤ sech(πQL). In the factorized representation the formal shift D^{1/4} P* D^{-1/4} translates the dilogarithms into a bounded strip, uniformly in real ν. Thus the centered Choi correction can become tiny, leaving only the positive vacuum term. The array can pass even for a wrong spectrum. A list of unrelated feasible matrix levels is especially weak evidence.

For graph tests let L have columns (f_ij, conjugate(f_ji)) and let G=L*L. For fixed ρ, G is known. The matrix L G^{-1} L* is the orthogonal projector onto the complex-linearized graph span. Its trace against a projector onto selected packets summed over copies is linear in the lift if the same packet test is used on each copy and there are no cross-sector blocks. Maximize captured weight, and inspect individual residuals after factorization. See action/coverage.py. Start with few targets compatible with the available dimension, increase the list, and do not let an optimizer move the targets along with the frame. An infinite collection of good Choi tests still needs graph exhaustion.

Measure the fraction of ||U*(ξ ⊗ f_a)||² outside the current GNS span on the second leg for fixed old a,ξ. Compute this on the full output group grid. A second compression of the group output loses norm independently. Limit tests to fixed old inputs with a growing buffer. On a coarse grid report unitarity, aliasing and resolution checks as well. If the learned action never acts on the centered sector or preserves extra vacuum modes, reject it.

## A pilot for multiplication

Start with two to four light species and a small expendable intermediate buffer. Try a short list of mixed ordered external words and Gaussian centers. For fixed weights each light intermediate species contributes a rank-one tensor in ordered pairs through a single C. Initialize with a linear fit or a Gram factorization, then optimize C itself. The norm of a coupling vector may be observable even when its basis is not. Impose cyclicity and reversal instead of unconstrained pairwise weights. A basis of Hermitian primaries admits orthogonal rotation within degeneracies.

To amortize channels.py evaluations, cache each ordered product T^m_{ij} on the common x-grid as well as its FFT. Contract opposite frequencies with D. The two pairings require no full four-index kernel cache. A cyclic rotation uses the last packet shifted by -iQ in its center. For the vacuum exchange use bilinear contractions and Kronecker deltas. One can precompute a coarse library of product shapes for a local fit, reduce by SVD, interpolate near the best points and reserve the original integrals for checking finalists. Monitor changes with radius, grid and pmax. Some choices of packets have large high-energy tails or near cancellations. Reject insensitive test shapes and test several tails before interpreting a missing peak. Include simultaneous action of arbitrary low generators rather than probing only powers of one field.

A quick shared-coupling fit using mixed Virasoro blocks may be much cheaper. Use it to propose and rank candidates, and check unseen contractions with the direct kernels. Conversely, use action or packet residuals to identify likely external dimensions for an independent chiral check. Do not equate exact boundary crossing and additional independent QBS equations by assumption. Their expected equivalence makes the common parametrization and conditioning the computational opportunity.
