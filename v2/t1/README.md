# T1 boundary and strip data

The two annulus solutions contain 45 candidate elementary boundaries in 15 triples, ordered by increasing g of the positive partner. Table III shows the first five triples. The [label map](../data/T1-boundary-labels.csv) records how the proposed Ising lines act. In each triple the order-two line exchanges the + and − partners and fixes the boundary ending in `_0`. The duality line maps a partner to the fixed boundary and the fixed boundary to the sum of the partners.

The [full catalogue](../data/branes.csv) contains the g values and gaps. The two annulus solutions share inputs. Their differences indicate sensitivity to truncation. A gap above one occurs for A01+, A01−, A01_0, A02+ and A02− in the primary solution. Machine-readable labels use ASCII signs.

* [pairs.csv](pairs.csv) covers the 1,035 unordered pairs including self strips. The `gap` fields give the smallest positive weight, and `nrel` counts positive weights below one. The suffix `_alt` refers to the alternative solution.
* [bulk.csv](bulk.csv) lists the bulk input. The arrays in [primary.npz](primary.npz) and [alternative.npz](alternative.npz) contain the labels, overlaps and positive strip weights. Self strips have one additional vacuum.
* [Vacuum bounds](vacuum_bounds.csv), [extended tests](vacuum_extended.csv) and [separation tests](distinct_boxes.csv) summarize conditional checks of elementarity and distinctness. Their theory key C117 corresponds to T1.

For example, read the strip between the first positive partner and the fixed member of its triple with NumPy.

```python
import numpy as np

with np.load("primary.npz", allow_pickle=False) as data:
    names = zip(data["first"], data["second"])
    j = next(i for i, pair in enumerate(names) if set(pair) == {"A01+", "A01_0"})
    lo, hi = data["offset"][j:j + 2]
    print(data["h"][lo:hi])
```

Run `python3 v2/verify.py --strips` from the repository root to check the gaps against both full arrays.
