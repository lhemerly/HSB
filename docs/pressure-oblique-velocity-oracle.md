# Manufactured pressure-ghost velocity diagnostic

An [oracle-assisted experiment](pressure-oblique-velocity-oracle-plan.md) replaced the copied velocity at every pressure ghost in the saved oblique channel with the analytical transient velocity at that ghost center. Its pressure targets, fractional interpolation, cap-first links, collision and copied nonequilibrium distribution were unchanged. Exterior velocities use odd reflection across the nearest wall. The analytical velocity is unavailable in a general flow and prescribing it alongside pressure can overspecify the physical problem; this is a diagnostic, **not a deployable boundary condition**.

| Case | Velocity error, unchanged → oracle | Pressure error, unchanged → oracle | Worst cap-flow error, unchanged → oracle |
| --- | ---: | ---: | ---: |
| N=8, 1x | 7.40% → 5.92% | 13.94% → 19.21% | 6.83% → 4.18% |
| N=16, 1x | 7.36% → 4.55% | 11.33% → 13.33% | 7.60% → 2.34% |
| N=16, 2x | 10.32% → 5.15% | 21.16% → 13.26% | 10.85% → 1.67% |
| N=16, 4x | 14.43% → 5.47% | 46.97% → 17.28% | 15.27% → 1.16% |

All eight cases completed the every-step positivity and Mach checks. N=16 successive velocity differences fell from 3.25% and 4.47% to 1.12% and 0.67%, passing the existing sensitivity gate. However, the oracle failed the overall fixed stage: all four pressure errors exceeded 10%; N=8 and the N=16 smaller-timestep cases exceeded the 5% velocity limit, and N=8 and N=16 smaller-timestep cases exceeded the 1% transverse limit. The previously frozen failure remains. The predeclared N=32 and aligned follow-ups were not run because the oracle stage failed.

The results show that prescribing this particular analytical ghost velocity can materially affect the saved cases, especially at smaller timesteps. They do not prove a unique cause or establish that pressure and velocity can be prescribed independently at an actual inlet. The largest terminal linear interpolation proxy across an exterior wall ghost in the oracle cases was 0.00240 lattice units; the proxy combines an exact ghost velocity with a numerical interior velocity and is not an exact wall measurement.

The [independent audit](evidence/pressure-oblique-velocity-oracle-audit.json) reconstructs the first and terminal steps in full 3D using direct evaluations of the analytical profile, verifies pressure and velocity at the ghost nodes, independently recalculates field errors and the last ledger, and checks total mass balance. The largest step discrepancy was 6.25e-17 population units, ghost-pressure discrepancy 6.62e-8 Pa, ghost-velocity discrepancy 1.73e-10 lattice units, and last-ledger discrepancy 5.03e-22 kg. Unchanged endpoints agreed with their archived f64 states within 5.47e-17. The checks do not independently replay all intermediate steps.

Eight forward processes took 5.84 s with maximum process RSS 130,312 KiB; the final audit took 1.46 s and peaked at 687,728 KiB. The [initial audit](evidence/pressure-oblique-velocity-oracle-initial-audit-failure.json) stopped on a planar-versus-four-plane shape mismatch. The corrected audit retains the same runs and thresholds. The [run manifest](evidence/pressure-oblique-velocity-oracle-run.json) and [raw archive](../data/direct-flow-validation/pressure-oblique-velocity-oracle.tar.zst) preserve source snapshots, states, ledgers and logs; all 71 archived files were verified by path, size and SHA-256.

The broader nonequilibrium-extrapolation idea has been studied for pressure and velocity boundaries, for example by [Guo, Zheng and Shi](https://cpb.iphy.ac.cn/en/article/doi/10.1088/1009-1963/11/4/310); that publication does not validate this mixed-boundary oracle or these specific results. The present cases are reused synthetic data and do not validate anatomy, GPU behavior, patient outcomes or clinical use.
