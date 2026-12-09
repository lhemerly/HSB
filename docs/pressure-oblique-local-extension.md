# Local extension for missing pressure-link neighbors

The [fixed experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-local-extension-plan.md) replaced the prior halfway fallback only where the next inward pressure-link node lies across a wall. It substitutes the current fluid cell for the missing node and evaluates the same link-wise interpolation with the true fraction. This constant extension is an exploratory numerical rule; it does not establish the cap pressure at that location or a physically valid corner boundary.

**The fixed stage failed.** All three N=16 candidates stopped at the first Mach-limit crossing, while the corresponding prior link-wise controls completed. The completed N=8 run failed the pressure and transverse-velocity limits.

| Case | Candidate outcome | Time at stop | Mach at stop or final time |
| --- | --- | ---: | ---: |
| N=8, 1x | Completed 91 steps; pressure and transverse gates failed | 0.20000 s | 0.13859 |
| N=16, 1x | Mach stop at step 39 of 363 | 0.02149 s | 0.16336 |
| N=16, 2x | Mach stop at step 43 of 726 | 0.01185 s | 0.16166 |
| N=16, 4x | Mach stop at step 47 of 1452 | 0.00647 s | 0.15206 |

The predeclared Mach maximum is 0.15. For completed N=8, velocity error was 3.18%, pressure error **11.77%**, worst cap-flow error 3.11%, and transverse fraction **1.055%**. The corresponding prior link-wise control had 3.52%, 8.07%, 3.59% and 1.040%. The N=16 final-time errors and timestep sensitivity are unavailable because their runs stopped; they are not treated as successful. The conditional N=32 and aligned challenges were not run, and no boundary was promoted.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-local-extension-audit.json) reconstructed first and terminal full-3D updates, including the local formula, stored pre-collision states, wall and collision corrections, and first/last cap ledgers. Its largest population difference was `3.47e-17`, and largest ledger difference `1.59e-22 kg`. The audited terminal mass balances without numerical-source subtraction were below `1.16e-16` of initial mass, including the stopped states; these checks do not make stopped or inaccurate runs acceptable. The audit uses the earlier audited wall and cap topology and does not replay intermediate steps.

Four forward processes took 0.77 s total and at most 55,308 KiB child RSS; the measured audit took 2.32 s and 57,360 KiB child RSS. The [run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-local-extension-run.json), [resource record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-local-extension-audit-resource.json), [archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-local-extension-archive.json) and [verified supplement](../data/direct-flow-validation/pressure-oblique-local-extension.tar.gz) preserve states, complete ledgers, selected source snapshots, failed results and logs. The archive verification also checked the prior control manifest, four control outputs and four terminal states. Original fixtures remain in earlier archives; the snapshots do not capture a complete dependency closure.

These are reused synthetic development cases. The finding does not prove a unique instability mechanism or establish anatomical, GPU, patient-specific or clinical validity. Production solver code is unchanged.
