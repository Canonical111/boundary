# The first fixed-charge scan

The December 21 search started from a family of boundary fits being continued in the central charge. The three-probe fits had 16 explicitly resolved nonidentity exchanges and a collection of positive atoms approximating the remaining contribution. The saved `h36` fit records retain those atoms as a numerical representation of the tail. [Example input fit near 1.148](generator/next/fits/h36148.jsonl) · [Intermediate charge inputs](generator/next/fits/h36half.jsonl)

At 15:15 CET, the original [`levelset.py`](generator/next/levelset.py) grouped the higher atoms to seed 24 explicit exchanges and then released their positions and couplings. The four batches contain all 132 fit records and the corresponding run logs.

| Batch | Trial charges | Records | Log |
|---|---|---|---|
| A | 1.15, 1.1505, 1.1495 | [longA.jsonl](generator/next/fits/longA.jsonl) | [longA](generator/next/log/longA) |
| B | 1.149, 1.1485, 1.148 | [longB.jsonl](generator/next/fits/longB.jsonl) | [longB](generator/next/log/longB) |
| C | 1.151, 1.1515, 1.152 | [longC.jsonl](generator/next/fits/longC.jsonl) | [longC](generator/next/log/longC) |
| D | 1.153, 1.154 | [longD.jsonl](generator/next/fits/longD.jsonl) | [longD](generator/next/log/longD) |

The observation reported at 15:18 CET was that the twentieth exchange, with boundary weight near 18, lost strength as the fit moved toward 1.148. Its squared OPE norm in the research normalization dropped from 12.47 at 1.15 to 4.90 at 1.1485. The saved fit at 1.148 gives 0.253 and a much larger fit cost. The logs label Taylor truncation by `K`, so `K=40` uses orders 0–79. These numbers come from the `1e-12` regulator rows.

The signed fit then allowed a diagnostic negative weight for that exchange. The first unbounded fit sometimes moved it far from the intended window. The subsequent bounded fit gave weights of approximately −1.26 at 1.148 and +4.92 at 1.1485 at the same truncation and regulator. A negative signed weight violates positivity for an isolated physical exchange. The archived residue source includes the same-day extension of its probe-count assertion to support the subsequent four-probe test. The sign change suggested a decoupling hypothesis to test with a 23-exchange model. [First signed fit](generator/next/log/mass1) · [Bounded signed fit](generator/next/log/mass2) · [Bounded fit parameters](generator/next/fits/mass2.jsonl)

## Replay from the saved starting fits

Run these commands from the archived `generator` directory in a scratch copy. The optimizer appends to the named fit record. The example replays two charges and uses distinct output tags to preserve the saved runs. The historical commands used the four batches listed above and appended an additional positive-tail fit under each `h24` tag. The early anchor tables have the same finite-difference step, `5e-7`, at every scanned charge.

```sh
bash run.sh next/jetbank.py starts/aw114800000.json,starts/aw114850000.json 3 40 115 768 72 1 0 1 5e-7
bash run.sh next/levelset.py 1.148,1.1485 24 28,36,40 replay-long
bash run.sh next/mass_edge.py 1.148,1.1485 replay-mass 40,36 105 direct
```

The signed fit interpolates the higher exchanges from the saved 24-exchange `longA` and `longB` fits. At each trial charge it takes the first 16 levels from the corresponding saved anchor as its initial values. The other fixed-charge tables can be generated with the same `jetbank.py` arguments and their listed anchor files. Table generation takes several minutes per charge and writes roughly 16 MB per charge. The archived records allow the tabulated results to be read without those tables. [Three-probe anchor at 1.148](generator/next/starts/aw114800000.json) · [Signed fit source](generator/next/mass_edge.py) · [Residue parameterization](generator/next/residue.py)

The two-charge replay was checked with the original saved block arrays. All 24 fixed-charge fit vectors and costs and all 16 signed fit vectors, costs and weights matched the archived records exactly.
