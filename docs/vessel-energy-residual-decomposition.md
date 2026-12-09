# Discrete 1D vessel-energy residual decomposition

The opt-in vessel-energy diagnostic now partitions each accepted MacCormack
update using the mechanical-energy gradient at the old cell state. It records
the nonlinear chain-rule remainder, spatial-flux work plus boundary transport,
viscous-source work plus stage viscous loss, boundary-flux correction work,
increment reconstruction work and a storage-evaluation gap. Their sum
reconstructs the previously reported signed vessel residual.

For the [predeclared synthetic case](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/vessel-energy-residual-decomposition-plan.md),
the accumulated terms over 0.08 s are:

| Algebraic term | Work (J) |
| --- | ---: |
| Chain-rule remainder | 1.252e-11 |
| Flux and boundary work | -1.468e-11 |
| Friction work and stage loss | 1.491e-13 |
| Boundary correction work | 1.004e-12 |
| Increment reconstruction work | 1.897e-23 |
| Storage-evaluation gap | -2.666e-26 |
| Reconstructed vessel residual | -1.009e-12 |

The largest terms have opposite signs and partly cancel. This partition depends
on the selected old-state gradient and the implemented discretization; the
individual terms are not independent physical losses or unique explanations of
the residual. The storage gap includes finite-precision evaluation and
summation effects. The residual remains signed and is not assumed dissipative.

The [arithmetic audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/vessel-energy-decomposition-audit.json) checks
every saved outer-step sum against the earlier vessel residual, reconstructs
endpoint energies from cell states and verifies that the previously saved
physical and energy fields are unchanged. The maximum per-step reconstruction
discrepancy was approximately `5.15e-27 J`. The audit does not independently
replay every internal stage. Separate manufactured tests check the analytical
energy gradient, a one-step boundary correction, uniform-flow friction and the
full decomposition identity.

Eight earlier trajectories were [replayed bit-for-bit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/vessel-energy-decomposition-replays.json).
The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/vessel-energy-decomposition-checks.json) contains
both Rust toolchains, strict Clippy, solver regressions, corruption checks and
selected source hashes. Those hashes do not cover the full transitive dependency
closure. The full trajectory and logs remain in the local ignored
`data/vessel-energy-decomposition-v1` directory.

This adds numerical diagnostic detail for one synthetic 0D/1D and quasi-static
wall case. It does not prove energy stability, resolve the cause of all flux
terms, or establish general 3D flow, fluid–structure interaction or clinical
accuracy. Previously recorded failed gates remain unchanged.
