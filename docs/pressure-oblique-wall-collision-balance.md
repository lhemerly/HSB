# Combined wall and collision rest-population balance

The [fixed experiment](pressure-oblique-wall-collision-balance-plan.md) combines the earlier per-cell wall adjustment with a separate post-collision rest-population adjustment. Both use the zero-momentum lattice direction and are recorded independently. This is a numerical mass-balance experiment on the same f64 planar cases; it is not a complete wall or energy model.

**The combined candidate failed the fixed overall stage.** It passed the wall-source, collision-source, mass-ledger, velocity and cap-flow checks in all four cases. N=8 exceeded the 1% transverse-velocity limit, and N=16 at 4x exceeded the 10% pressure limit. The N=16 successive velocity differences were 0.36% and 0.64%: both below 2%, but increasing rather than nonincreasing.

| Case | Velocity error | Pressure error | Worst cap-flow error | Transverse fraction | Mass balance without source subtraction |
| --- | ---: | ---: | ---: | ---: | ---: |
| N=8, 1x | 3.10% | 7.57% | 2.59% | 1.05% | 1.41e-16 |
| N=16, 1x | 1.88% | 6.22% | 2.04% | 0.48% | 1.59e-16 |
| N=16, 2x | 1.90% | 7.51% | 1.85% | 0.49% | 1.87e-16 |
| N=16, 4x | 1.73% | 11.53% | 1.24% | 0.51% | 3.11e-16 |

The last column is the absolute final-minus-initial interior mass plus outward port transfers, divided by initial mass, without subtracting either numerical source. Across the four cases, the signed net wall and collision contributions were at most `2.56e-19` and `5.35e-19` of initial mass respectively. The underlying corrections were nonzero: the accumulated absolute raw collision contribution ranged from `2.26e-6` to `4.13e-5` of initial mass, and raw wall contribution from `1.16e-4` to `1.16e-3`. Cancelling these terms changes the discrete trajectory and does not establish continuum accuracy, interface energy conservation or a general physical boundary.

Compared with the wall-only correction, the combined correction makes only small changes to the observed errors and does not resolve the failed gates. All twelve runs completed the every-step positivity and Mach checks. The fixed stage failed, so the conditional N=32 and aligned follow-ups were not run and no boundary was promoted.

The [independent audit](evidence/pressure-oblique-wall-collision-balance-audit.json) rebuilds the wall and cap stencils and independently reconstructs first and terminal full-3D updates, wall and collision adjustments, ghost conditions and the eight-column ledger. It checks the per-cell balances and zero rest-direction momentum, cumulative contributions and reference metrics. The largest first/terminal population discrepancy was `4.86e-17`, last-ledger discrepancy `2.92e-22 kg`, ghost-pressure discrepancy `2.75e-8 Pa`, and ghost-velocity discrepancy `1.18e-10` lattice units. Both controls exactly match their earlier saved f64 terminal states. The audit does not independently replay every intermediate timestep.

The initial audit passed integrity while reporting the physics-stage failure. A second audit added explicit first-step local balance checks, and the final audit additionally reports the mass balance without source subtraction; fixed gates and numerical metrics were unchanged. Twelve forward processes took 13.48 s with maximum process RSS 106,884 KiB; the final audit took 6.95 s with reported peak RSS 687,728 KiB. The [run record](evidence/pressure-oblique-wall-collision-balance-run.json) and [verified archive](evidence/pressure-oblique-wall-collision-balance-archive.json) preserve all three audits, states, ledgers, source snapshots and logs. The snapshots are not the complete dependency closure. These are reused synthetic planar cases, with no anatomical, GPU, patient-specific or clinical validation.
