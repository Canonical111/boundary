# C148 spin-six positivity check

The earlier `rq23` sphere fit gives a spin-six pair at Δ = 6.894711632517979 with fitted magnitude |C₁₃,₁₃,H| ≈ 0.03924 per spin orientation. Identical-scalar pillow crossing bounds the magnitude below 0.01869 at these kinematics.

Run from the repository root with Python 3.9 or later and assertions enabled.

```sh
QBS_INTERVAL_PLACES=136 python3 -B examples/c148/positivity/pair_exact.py
```

The [witness](spin_six.json) fixes the central charge and the dimensions of the 13 light scalar exchanges and the proposed spin-six exchange. It allows each light diagonal magnitude to vary between one half and one and a half times its fitted value. The hypotheses assume discrete compact unitarity, the spin pairing and reflection conventions of the fit, and a floor of Δ = 1.5 for any additional scalar that couples to two copies of scalar 13.

The verifier lower-bounds the identical-field channel using the spin-six pair and its descendants through level 68 per chirality. Crossing and positivity bound the crossed channel from above with a remainder whose energy floor follows from the hypotheses. The comparison already fails at half the fitted spin-six magnitude. The code uses outward-rounded intervals for the elliptic recursion and for both sides of the inequality. The exclusion concerns this exchange and the specified kinematics.

The stored rescaled amplitude is `X = 4**Delta * sqrt(2) * C` for the pair. The script divides out this factor when reporting the magnitude per spin orientation. The first two amplitude columns for the spin-six row are unused by the upper bound.

The saved input and recursion come from `generator/intrinsic/reports/spin_six.json` and `generator/intrinsic/pair_exact.py` in the research workspace. The arithmetic module uses the required routines from that workspace’s `gap_verify.py`, `relevance_bound.py` and `annulus_verify.py`.
