# Geometrically interpolated wall links in the oblique channel

A [fixed synthetic experiment](pressure-oblique-interpolated-wall-plan.md) combined the earlier convex cap-velocity reconstruction with linear wall-link interpolation based on each planar wall intersection. The wall treatment follows the approach described by [Bouzidi, Firdaouss and Lallemand](https://doi.org/10.1063/1.1399290); cap-first or tied links retain the original rule, and a missing second fluid node falls back to halfway reflection. This particular mixed cap/wall implementation is experimental f64 research code.

**The candidate failed the fixed overall stage**, despite substantially lower reference errors. Every candidate met the velocity, pressure, cap-flow and transverse-velocity limits on the four reused cases. However, every candidate failed the original mass-conservation limit, and N=16 failed the requirement that successive timestep differences be nonincreasing.

| Case | Velocity error, convex → wall interpolation | Pressure error, convex → wall interpolation | Worst cap-flow error, convex → wall interpolation | Candidate relative mass residual |
| --- | ---: | ---: | ---: | ---: |
| N=8, 1x | 7.04% → 2.90% | 12.35% → 2.74% | 6.07% → 2.65% | 1.004e-3 |
| N=16, 1x | 6.01% → 1.42% | 8.64% → 2.58% | 5.72% → 1.58% | 5.210e-5 |
| N=16, 2x | 6.81% → 1.78% | 11.50% → 3.90% | 6.41% → 1.89% | 5.273e-5 |
| N=16, 4x | 7.33% → 2.54% | 13.03% → 7.08% | 7.00% → 2.66% | 6.931e-5 |

The mass limit is `1e-8` relative to initial interior mass. The signed cumulative numerical wall contribution divided by that mass was `+1.004e-3` for N=8 and `-5.210e-5`, `-5.273e-5`, `-6.931e-5` for the three N=16 timesteps. Including this term closes the bookkeeping identity to at most `1.68e-16` relative error, but a numerical wall source is not physical conservation and was **not** subtracted to pass the mass gate. The N=16 successive velocity differences were 0.45% and 0.81%: both below 2%, but increasing. All twelve runs completed the every-step positivity and Mach checks.

At N=8, 362 links per plane used wall interpolation, including 221 below half-link; at N=16, 742 links per plane used it, including 281 below half-link. Three links per plane in each geometry lacked the required second fluid cell and retained halfway reflection. The bounded cap pressure fractions and remaining mixed-boundary assumptions are unchanged. As the stage failed, the conditional N=32 and aligned follow-ups were not run; no production boundary has been accepted.

The [independent audit](evidence/pressure-oblique-interpolated-wall-audit.json) rebuilds wall and cap intersections, fallback decisions and cap stencils, then reconstructs first and terminal 3D updates and the separate wall, port and collision ledger. It independently recomputes the reference errors and mass gates. The largest first/terminal population discrepancy was `4.86e-17`, last-ledger discrepancy `5.03e-22 kg`, ghost-pressure discrepancy `6.62e-8 Pa`, and ghost-velocity discrepancy `1.23e-10` lattice units. The unchanged and earlier convex endpoints match their saved f64 states within `1e-12` population units. The audit does not independently replay every intermediate timestep.

The twelve forward processes took 10.13 s, with maximum process RSS 106,592 KiB; the audit took 3.24 s with reported peak RSS 687,728 KiB. The [run record](evidence/pressure-oblique-interpolated-wall-run.json) and [verified archive](evidence/pressure-oblique-interpolated-wall-archive.json) retain links, states, full ledgers, scripts and logs. The source snapshots do not cover the complete dependency closure. These are reused synthetic planar cases, with no anatomical, GPU, patient-specific or clinical validation.
