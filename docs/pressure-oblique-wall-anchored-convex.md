# Wall-anchored convex oblique ghost velocity

The [fixed follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-wall-anchored-convex-plan.md) augments the earlier convex tangential interpolation with zero-velocity samples at the two known planar walls. A ghost outside a wall is clamped to that wall's zero velocity. The same pressure interpolation, collision, links and nonequilibrium reconstruction are retained. The construction applies to this known synthetic channel and does not impose no-slip on every fluid-to-ghost streaming link.

**The wall-anchored candidate failed the fixed accuracy stage.** Compared with the earlier convex candidate on the same cases, it produced slightly lower pressure errors but higher velocity and worst cap-flow errors in all four cases. These are comparisons on reused synthetic cases, not evidence of general behavior.

| Case | Velocity error, convex → wall | Pressure error, convex → wall | Worst cap-flow error, convex → wall | Wall transverse fraction |
| --- | ---: | ---: | ---: | ---: |
| N=8, 1x | 7.04% → 7.71% | 12.35% → 12.28% | 6.07% → 7.21% | 2.47% |
| N=16, 1x | 6.01% → 6.06% | 8.64% → 8.51% | 5.72% → 5.80% | 0.89% |
| N=16, 2x | 6.81% → 6.92% | 11.50% → 11.32% | 6.41% → 6.58% | 0.96% |
| N=16, 4x | 7.33% → 7.58% | 13.03% → 12.70% | 7.00% → 7.35% | 0.99% |

All four wall runs exceeded the fixed 5% velocity limit. N=8 also exceeded the 10% pressure and 1% transverse limits; N=16 at 2x and 4x exceeded the pressure limit. All candidate cap-flow checks and the N=16 transverse checks passed. N=16 successive timestep differences were 0.93% and 0.77%, satisfying the existing 2% nonincreasing sensitivity gate. All twelve runs completed their every-step positivity and Mach checks. Because the accuracy stage failed, the conditional N=32 and aligned follow-ups were not run; no production boundary has been accepted.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-anchored-convex-audit.json) rebuilds original-fluid and virtual-wall stencil selection, convex weights, first and terminal full-3D updates, ghost conditions, final ledger and mass balance, and reference metrics. Three of 23 N=8 pressure ghosts and two of 45 N=16 ghosts per plane use a positive virtual-wall weight; one per plane is outside and clamped. The largest reconstructed population difference was `2.78e-17`, ghost-pressure difference `6.62e-8 Pa`, ghost-velocity difference `1.73e-10` lattice units, and relative mass residual `1.68e-16`. Unchanged and previous-convex terminal states exactly matched their earlier saved f64 states. The audit does not independently replay every intermediate timestep.

The twelve processes took 9.04 s with maximum process RSS 105,820 KiB; the audit took 2.69 s with reported peak RSS 687,728 KiB. The [run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-anchored-convex-run.json) and [verified archive](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-anchored-convex-archive.json) retain scripts, stencils, states and ledgers; earlier archives contain the original fixture and comparison states. Source snapshots do not cover the complete dependency closure. No anatomical, GPU, patient-specific or clinical validation follows.
