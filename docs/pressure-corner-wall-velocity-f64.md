# Experimental wall-aware pressure-ghost velocity

The [predeclared experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-corner-wall-velocity-plan.md) keeps the
saved cap-first source links and prescribed pressure interpolation. At a
pressure ghost beyond a planar wall, it instead linearly extrapolates the
selected interior velocity through zero at the wall. The ghost's equilibrium
uses that extrapolated velocity, while its nonequilibrium part comes from the
interior. This is an experimental f64 formulation, not a production boundary
or a complete mixed-boundary model.

**All fixed candidate gates passed** in the three aligned synthetic phase
settings. The two shifted-wall settings had failed the original timestep
sensitivity check. Their successive f64 velocity changes, normalized by the
appropriate analytic norm, were:

| Cap phase / wall phase | Unchanged 1x→2x / 2x→4x | Wall-aware 1x→2x / 2x→4x |
| --- | --- | --- |
| 0 / −0.23 | 0.445% / 0.607% | 0.297% / 0.214% |
| +0.17 / −0.23 | 0.432% / 0.608% | 0.286% / 0.209% |
| +0.17 / 0 | 0.293% / 0.220% | 0.248% / 0.058% |

At 1452 steps, pressure error changed from 2.456% to 0.784% for the first
shifted case and from 4.659% to 1.574% for the second. The candidate's
shifted-wall velocity errors remained about **4.72%**, close to the 5% gate.
The unshifted-wall phase control also passed, but is not an independent
anatomical holdout. Pressure, velocity and both cap-flow errors met their
declared limits in all nine candidate cases.

The wall-distance ratio was `−27/73` for each of the eight affected ghosts in
the shifted cases and `−1` in the unshifted control. An independent
component-wise audit reconstructed the f64 first step and the selected final
ledger. At both saved first and final states it checked the fractional ghost
density and the linear zero-velocity interpolation at the wall. The maximum
first-step discrepancy was `4.34e-18` population units; the maximum ghost
density, ghost-velocity and interpolated-wall-velocity discrepancies were
`2.51e-11`, `9.01e-11` and `4.64e-11` in lattice units, respectively.
Population positivity and Mach were sampled every 64 steps and at the end.
The unchanged f64 baselines matched the saved f32 CPU fields within the
predeclared 1% bounds.

The candidate preserves the **cap-first classification** that the earlier
bounceback counterfactual violated. It does not establish that a linear
velocity profile, copied nonequilibrium part, pressure interpolation or
corner treatment is generally accurate. A later [oblique challenge](pressure-oblique-wall-velocity-f64.md)
failed its accuracy checks, developed invalid sampled populations at smaller
timesteps, and was a no-op on the saved N=32 geometry. The aligned experiment
does not resolve shifted wall-location error or validate GPU, anatomical or
clinical behavior.

The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-corner-wall-velocity-f64-run.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-corner-wall-velocity-f64-audit.json)
retain every case, gate, baseline comparison and source hash. The first
shifted baseline was reused from the earlier f64 archive; fifteen new runs
used at most 45,812 KiB RSS and took 28.38 s in total. The audit took 1.10 s
and 118,368 KiB peak RSS. Compressed fields, ledgers and source snapshots
remain in `data/direct-flow-validation/pressure-corner-wall-velocity-f64-v1`.
