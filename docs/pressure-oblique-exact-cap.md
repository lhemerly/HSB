# Exact cap-intersection fractions in the oblique channel

The [fixed experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-exact-cap-plan.md) replaced the 0.25 pressure-fraction floor with each selected link's true geometric cap intersection, while retaining the combined wall and collision balances and convex cap velocity. This is a synthetic f64 research path; the production pressure-domain constructor still requires fractions of at least 0.25.

**The exact-fraction stage failed.** Three of four exact-fraction runs stopped at the first detected Mach or nonpositive-population violation, so their final-time reference errors and timestep sensitivity are unavailable. The remaining N=16 1x run completed and passed its individual reference and accounting checks; it does not make the full stage pass.

| Case | Exact-fraction outcome | First stop time | Maximum Mach observed |
| --- | --- | ---: | ---: |
| N=8, 1x | Mach limit at step 12 | 0.02637 s | 0.16780 |
| N=16, 1x | Completed 363 steps | — | 0.06747 |
| N=16, 2x | Nonpositive population at step 148 | 0.04077 s | 0.12431 |
| N=16, 4x | Mach limit at step 105 | 0.01446 s | 0.15868 |

The predeclared Mach limit is 0.15, with strictly positive populations required every step. At N=8, 12 of 23 pressure links per periodic plane have true fractions below 0.25; the minimum is 0.02776. At N=16, 19 of 45 do, with minimum 0.06553. Removing the bound can amplify ghost-pressure extrapolation; these observed stops do not by themselves establish a unique instability mechanism or prove all exact-fraction methods unstable.

The completed N=16 1x case had 1.98% velocity error, 5.86% pressure error, 2.16% worst cap-flow error and 0.48% transverse fraction, all within the fixed individual limits. Its bounded-fraction control had 1.88%, 6.22%, 2.04% and 0.48% respectively. Both remain reused development cases. With the other exact-fraction runs stopped, the fixed N=16 timestep-sensitivity check fails for missing results; the conditional N=32 and aligned follow-ups were not run.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-exact-cap-audit.json) reconstructs true intersections from geometry, cap and wall stencils, first and terminal full-3D steps, local wall and collision balances, ghost constraints, last ledger and cumulative mass terms. It checks the true-intersection linear pressure proxy at the saved endpoints. Across all runs, the largest reconstructed first/terminal population discrepancy was `3.34e-16`, last-ledger discrepancy `2.92e-22 kg`, ghost-pressure discrepancy `1.42e-5 Pa`, and ghost-velocity discrepancy `6.56e-10` lattice units. Stopped states remain failed even when their saved endpoint accounting checks pass. The audit does not independently replay every intermediate step; the forward runs checked each step.

Eight forward processes took 5.97 s, with maximum process RSS 106,872 KiB; the audit took 6.17 s with reported peak RSS 687,728 KiB. The [run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-exact-cap-run.json) and [verified archive](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-exact-cap-archive.json) retain fractions, stencils, stopped states, complete ledgers, scripts and logs. Earlier archives retain input fixtures and bounded controls; source snapshots do not cover the full dependency closure. No boundary was promoted, and no anatomical, GPU, patient-specific or clinical validation follows.
