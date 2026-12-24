# Open after saving predictions

These are three diagnostic self-boundary spectra at c=8/7. They need not be the only solutions. Use the ordered lists in results.txt and inspect characters.py. This calculation uses chiral branching, the neutral parafermion vacuum and spin-one representations, and a charge-conjugation projection. No bulk or annulus equations are used.

- The vacuum boundary for the Z5 parafermion chiral algebra has distinct positive Virasoro primary weights 3, 4, 5, 8, 10 and 12 through weight 12.
- Its charge-conjugation-invariant vacuum subalgebra gives the orbifold vacuum boundary with 4, 8, 10 and 12 through weight 12. The odd fields at 3 and 5 in the parent cannot be seen in a 4 × 4 self-product. Agreement there cannot tell the two algebras apart.
- With spin convention (j,n)=(1/2,1) the parafermion Cardy self-spectrum follows from multiplying the label by its conjugate, giving (0,0) and (1,0). Positive weights below 6 are 2/7, 9/7, 3, 23/7, 4, 5 and 37/7, with the last occurring twice. This tests identification of nonintegral labels and degeneracy.

For a coupling check the unit two-point normalization of the spin-four generator in the orbifold gives |C_444|² = 2376/1843, |C_448|² = 3450666069/39900893. The optional scan.py checks this using a meromorphic singular-part ansatz and exact Gram inversion. This is a forward diagnostic with special assumptions. Do not use it as an unrestricted search.

The script characters.py expands the neutral affine SU(2) level-5 Weyl–Kac numerators to grade 12 after removing the Cartan boson. Write χ_j as the finite SU(2) spin-j character and φ=∏_{n≥1}(1−q^n). The parent uses χ_0−q^6χ_6+q^8χ_7, the spin-one module uses χ_1−q^4χ_5+q^10χ_8, each divided by ∏(1−q^n x)(1−q^n/x) and projected to x^0. The Weyl reflection swaps the two root oscillators and has trace (−1)^j in integer-spin χ_j, giving the twined neutral vacuum (1−q^6−q^8)/φ(q²) to this order. Average with the parent for the even part. Multiply by φ(q) and add q for the missing vacuum descendant. The spin-one grading starts at h=2/7.

References for conventions and the known examples include [Maldacena, Moore and Seiberg, §2](https://arxiv.org/abs/hep-th/0105038), [Blumenhagen et al., near (2.2.15)](https://arxiv.org/abs/hep-th/9406203), and [Candu et al., (2.8)](https://arxiv.org/abs/1211.3113). The multiplicities above are computed here.
