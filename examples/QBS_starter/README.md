# Quantum boundary space starter kit

Read quantum-boundary-prompt.md and notes/search.md. Keep after_fit/ closed until the first spectrum prediction has been saved. The bundle contains numerical building blocks and small tests, not a finished inverse solver.

## Quick checks

Use Python 3.11+ with NumPy and SciPy. Optional mpmath is for the single-correlator control, SymPy for an after-fit reference. From the extracted QBS_starter directory run

```sh
export OPENBLAS_NUM_THREADS=1
python action/coverage.py
python products/packets.py
python products/product.py
python products/channels.py
python action/pilot.py
```

The included text logs give example outputs. The two main routes use different coordinates.

- action/gb87.py implements the adjoint of the principal-series corepresentation in (6.7) **after** applying V_ν. It fixes c=8/7. To scan c, recompute Q, b, q, the product length and the h-to-ν conversion. The code uses unitary grids and packet columns with square-root weights. Keep the vacuum separate. action/pilot.py exercises the Choi kernel at two arbitrary weights. Both can pass. action/coverage.py implements graph distances and lost squared norm, with a toy test. notes/matrix-action.tex contains the matrix criterion and precise conventions. Its worked numerical example is at b=1. notes/ising-classification.tex is optional background for the finite case.
- products/ uses the paper's **original** position coordinates and works at real principal labels near c=8/7. Use ν=sqrt(h−δ) and the separate vacuum terms. For real ν the change from original coordinates to action coordinates multiplies the momentum wavefunction by s_b(p+ν). The position and momentum Fourier convention is exp(−2πipx). Reconcile modes, units and quadrature weights before comparing vectors. Scalar spectra are unchanged.
- packets.py provides s_b, the Barnes normalization, and two- and three-point forms on Gaussians. The three-point integral eliminates a common translation analytically and uses one convolution of the two differences. product.py evaluates the normalized bilinear map T on a grid via Toeplitz multiplication. channels.py contracts a pair of products with the invariant bilinear form. It returns one intermediate term before multiplying by C's. Passing m=None selects the vacuum. Use species Kronecker deltas even for distinct fields with equal h.
- Example checks compare KMS cyclicity, two numerical prescriptions for the same three-point integral, and rotation and grid refinement for one channel. They check selected packets only. Contours for complementary series are not implemented. Do not treat the near-zero interval 0<h<δ as excluded. With complex centers and large labels monitor loss of precision, resolution and the size of every tail. Keep shifts within the stated open strips. The normalization is shared between the two three-point calculations, so agreement alone cannot verify its absolute magnitude.
- controls/primal_h5.py is a deliberately weak test. It gives a positive finite solution of 48 odd chiral crossing equations for one identical primary at h=5. The weights include the elliptic factor. It illustrates how a good four-point fit can coexist with no evidence about the other products. Skip rerunning it unless useful.

The reference is [Mazáč, arXiv:2611.06907](https://arxiv.org/abs/2611.06907), especially the real structure, Clebsch–Gordan transform, trilinear normalization, product expansion and associativity in §§6–8. If the main paper is inaccessible, the conventions in the prompt, code and notes are enough to begin.
