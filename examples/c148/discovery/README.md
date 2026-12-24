# The first C148 discovery run

This is a compact snapshot of the December 21, 2026 run that found the candidate near $c=1.148$. It accompanies the [original chat history](../../../docs/history/execute-quantum-boundary-spaces.md). The paths below preserve the original layout so that readers can match the scripts, fit names and logs to the transcript.

| Paris time | What the run found | Original code and intermediate results |
|---|---|---|
| 15:18 | A weak exchange near $h=18$ lost strength as the charge approached $1.148$. The subsequent signed test compared this contribution on both sides. | [Early scan, fit trajectories and sign test](EARLY-SCAN.md) |
| 17:39 | Releasing the charge and removing the exchange gave a conditional estimate near $1.14810345$. | [Free-charge fit, seeds and numerical replay](CONDITIONAL-FIT.md) |
| Evening | Explicit finite sums gave better crossing agreement near that charge than for the same branch at $8/7$. A separate continuation from $8/7$ reached $1.14823$. | [Multiprecision code, saved fits and residuals](FINITE-CROSSING.md) |
| Before the 23:38 wrap-up | The proposed 25-level spectrum passed the finite annulus test. A higher-charge alternative also passed. | [Annulus code, positive fits and conditional exclusions](ANNULUS.md) |

The two-start follow-up converged to $1.148103447$ in the no-exchange model. Varying the truncation and treatment of the unresolved spectrum moved the last digits. The sign of the trial exchange was a diagnostic for an assumed spectrum. The tables track that assumption and preserve the original outputs. [Two-start trajectories](boundary-check/charge/without.csv) · [Signed scan](boundary-check/charge/signed_scan.csv) · [Sensitivity table](boundary-check/charge/conditional.csv) · [Boundary weights](boundary-check/charge/endpoint.csv) · [Fit checkpoint](boundary-check/charge/endpoint.json)

The snapshot is about 5.7 MB before compression. Run `shasum -a 256 -c SHA256SUMS` from this directory to verify it. Use a scratch copy for numerical runs so that generated files stay separate from the archived outputs. The guides distinguish the stages that can be replayed directly from saved fits from those that first need the intermediate Virasoro block tables. The large generated tables and the broader exploratory workspace are outside this snapshot. The later overnight spectrum is available separately. [C148 frozen bulk spectrum](../../../data/C148/torus_forecast.json) · [Later numerical replays](../../../docs/reproduce.md)
