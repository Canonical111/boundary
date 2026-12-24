# Check the C117 current-exclusion witnesses

Run from the repository root with Python 3.10 or later.

```sh
python3 examples/c117/check_currents.py
```

The [245-multiplet hypothesis](../../data/C117/spectral_hypothesis.json) fixes the low nonchiral spectrum up to intervals and includes a unique vacuum, parity, integer spin, a nonanomalous involution and the proposed self-orbifold spectral identity. Additional primaries are allowed from full dimension 12. The [contracted bands](../../data/C117/bt105.csv) and [twist bounds](../../data/C117/gaps_final.csv) use these assumptions.

For the cases left open by the modular tests, take a putative least-spin Hermitian holomorphic primary current $W$ and the odd scalar in slot 5. At fixed right weight the [saved separation](../../data/C117/hol1_separation.csv) leaves only this scalar through spin 11. The meromorphic correlator of two $W$ insertions and two scalars has two series for the same finite polynomial. The current channel fixes the early coefficients from the vacuum block. In the scalar channel they are linear in nonnegative squared amplitudes, with the scalar exchange absent for an odd current or odd spin.

The script verifies the two [amplitude contradictions](../../data/C117/hol1.csv) and all ten [linear witnesses](../../data/C117/hm1.csv) for the spins $18,20,22,23,24$ and both charges. For each witness it bounds the vacuum combination above by a negative number and every allowed exchange combination below by zero or a positive number. It uses exact fractions from the [archived block enclosures](../../data/C117/hm1_data.csv). Here $n=-1$ denotes the vacuum polynomial coefficient and $n\geq0$ the left-weight increment of an exchanged primary. The witnesses depend on the block enclosures and the preceding modular results. They rule out twist zero under those inputs and give no uniform positive margin at these spins.
