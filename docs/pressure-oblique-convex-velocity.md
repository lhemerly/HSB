# Convex velocity interpolation at oblique pressure ghosts

A research-only [fixed experiment](pressure-oblique-convex-velocity-plan.md) tested a bounded replacement for copying the adjacent cell's velocity to an oblique pressure ghost. It interpolates post-collision velocities from nearby original-fluid cells using nonnegative weights in the known planar wall-tangent coordinate. If available samples do not bracket a ghost's coordinate, it uses the nearest one-sided sample. Pressure interpolation, collision, cap-first links and copied nonequilibrium distributions remain unchanged. This planar construction does not enforce no-slip at the cap-wall intersection or specify a general curved-port condition.

**The candidate failed the fixed overall accuracy stage.** All runs completed their every-step positivity and Mach checks. N=16 timestep sensitivity passed: successive normalized velocity differences were 0.88% and 0.60%, compared with 3.25% and 4.47% for the unchanged boundary. The velocity limit remains 5%, pressure 10%, each cap flow 10%, transverse velocity 1%, and both timestep differences must be at most 2% and nonincreasing.

| Case | Velocity error, unchanged → candidate | Pressure error, unchanged → candidate | Worst cap-flow error, unchanged → candidate | Candidate transverse fraction |
| --- | ---: | ---: | ---: | ---: |
| N=8, 1x | 7.40% → 7.04% | 13.94% → 12.35% | 6.83% → 6.07% | 2.50% |
| N=16, 1x | 7.36% → 6.01% | 11.33% → 8.64% | 7.60% → 5.72% | 0.89% |
| N=16, 2x | 10.32% → 6.81% | 21.16% → 11.50% | 10.85% → 6.41% | 0.96% |
| N=16, 4x | 14.43% → 7.33% | 46.97% → 13.03% | 15.27% → 7.00% | 0.99% |

Every candidate exceeds the velocity limit. N=8 also exceeds pressure and transverse limits; N=16 at 2x and 4x exceeds the pressure limit. The 1x N=16 pressure, all candidate cap-flow, and all N=16 candidate transverse checks pass in these cases. These improvements on reused cases do not justify promotion: the predeclared overall stage failed, so the conditional N=32 and aligned follow-ups were not run. The original frozen benchmark failures remain unchanged.

The independent [audit](evidence/pressure-oblique-convex-velocity-audit.json) rebuilds the stencils from the source geometry, verifies their original-fluid membership, nonnegative weights and unit sums, and independently reconstructs the first and terminal full-3D steps, ghost conditions, last ledger, total mass balance and reference metrics. There were 23 pressure ghosts per plane at N=8 and 45 at N=16; three and two respectively used a one-sided sample. The largest first/terminal population discrepancy was `2.09e-17`; the largest reconstructed ghost pressure error was `6.62e-8 Pa`, and largest ghost velocity discrepancy was `1.23e-10` lattice units. The audit checks saved endpoints rather than independently replaying every intermediate step. Unchanged endpoints match the earlier f64 archive within `1e-12` population units.

Eight forward processes took 5.89 s, with maximum process RSS 105,652 KiB; the final audit took 1.70 s with peak RSS 687,728 KiB. An initial run wrapper accidentally launched the earlier oracle script; its baseline ran and the candidate invocation failed before starting. The [failure record](evidence/pressure-oblique-convex-velocity-initial-failure.json) and both attempts are preserved. After a successful initial audit, the final audit added first-step ghost checks and stronger previous-archive binding; the physics metrics and gate outcomes were unchanged. The [run record](evidence/pressure-oblique-convex-velocity-run.json) and [archive record](evidence/pressure-oblique-convex-velocity-archive.json) bind the selected source, outputs and logs. The archive does not contain every original fixture or the complete dependency closure.

These are reused synthetic planar cases. No production implementation, anatomical, GPU, patient-specific or clinical validity is established.
