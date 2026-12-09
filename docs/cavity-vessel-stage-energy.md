# Accepted-stage 1D vessel energy

An opt-in bounded network advance now records vessel elastic and kinetic
storage at the start and end of an interval, plus viscous loss and signed
boundary pressure and kinetic work at the accepted MacCormack stages. The
cavity's `trial_with_stage_energy` path uses this diagnostic for each pressure
candidate and returns only the selected candidate's report. Ordinary network
and cavity advances do not request it. Failures and cancellation retain the
existing all-or-nothing commit behavior.

Boundary work is summed over **every segment end**, including internal
junctions and RCR interfaces. It is not automatically a net external loss.
The vessel residual is final minus initial vessel energy plus stage viscous
loss and boundary work. It is signed and includes numerical and quadrature
effects; it is not classified as positive numerical dissipation.

For the [predeclared 128-cell synthetic case](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/cavity-vessel-stage-energy-plan.md),
the [independent arithmetic audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/cavity-vessel-stage-energy-audit.json)
reconstructs vessel energy from all saved cells and checks the port work and
combined circuit/cavity/vessel identity. Maximum per-step port kinetic-work
mismatch is `1.58e-29 J`; maximum combined-identity discrepancy is
`3.05e-24 J`. Those are arithmetic checks, not proofs of physical energy
conservation.

| Accumulated quantity over 0.08 s | Work (J) |
| --- | ---: |
| Vessel viscous loss | 1.607e-10 |
| Vessel boundary static-pressure work out | -3.930e-10 |
| Vessel boundary kinetic transport out | 2.817e-15 |
| Signed vessel residual | -1.009e-12 |
| Circuit-side source plus cavity-side endpoint source | -2.041e-12 |
| Combined accounted balance | -3.050e-12 |

The combined balance includes the reported source timing mismatch and signed
vessel residual, along with much smaller circuit and cavity-step residuals.
The wall's separately recorded backward-Euler term is `9.333e-13 J` and is
included in the accounting. This reveals effects that the earlier endpoint
estimate could not separate, but does not identify the physical or numerical
cause of the vessel residual.

Tests verify analytic uniform-flow energy and predictor-stage viscous loss,
restriction multipliers, port orientation, internal-junction transport, an RCR
face, cancellation, diagnostic overflow, budget rollback and bit-identical
physical states. Seven earlier trajectories were [replayed bit-for-bit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/cavity-vessel-stage-energy-replays.json).
The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/cavity-vessel-stage-energy-checks.json) records
both Rust toolchains, strict Clippy, corruption checks and selected source
hashes. The hashes do not cover the full dependency closure; trajectories and
logs remain in the local ignored `data/cavity-vessel-stage-energy-v1` directory.

This is one synthetic quasi-static cavity/0D/1D experiment. Capacitor and
junction energy models, active chamber work, 3D fluid momentum, dynamic wall
coupling and clinical validation are not established. The original 3D
pressure-refinement and other recorded failures remain unchanged.

A later [discrete residual decomposition](vessel-energy-residual-decomposition.md)
partitions the signed vessel residual into chain-rule, flux, friction,
boundary-correction and floating-point terms. The partition is algebraic and
does not establish which terms represent physical dissipation.
