# Periodic oblique staircase-wall control

A separately planned [periodic body-force control](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/oblique-wall-isolation-plan.md)
tests a straight channel with the same width, fluid properties, angle and
transient analytical reference as the failed [oblique pressure-port challenge](oblique-pressure-channel.md).
It removes both pressure ends and drives the periodic channel with a lattice-x
body force whose axial projection matches the earlier pressure gradient. A
transverse hydrostatic pressure initializes the rotated case. The stripe uses
periodic lattice seams and a different wall phase, so this is not a perfect
one-variable comparison with the finite pressure-end channel.

Both orientations passed the predeclared velocity, flow, transverse-velocity,
refinement, mass-drift and Mach checks on CPU and Vulkan. Independent CPU
results are below; flow is computed as the mean sampled axial velocity times
the nominal channel width and compared with the analytical per-span flux.

| Orientation | N | Velocity L2 error | Flow error | Transverse / reference velocity |
| --- | ---: | ---: | ---: | ---: |
| Aligned | 8 | 1.60% | 0.33% | 0.000015% |
| Aligned | 16 | 0.41% | 0.082% | 0.000017% |
| Aligned | 32 | 0.10% | 0.021% | 0.000023% |
| Oblique | 8 | 6.10% | 4.90% | 1.91% |
| Oblique | 16 | 2.89% | 2.65% | 0.67% |
| Oblique | 32 | 1.37% | 1.25% | 0.23% |

The fine-grid oblique errors are far smaller than the frozen pressure-port
case's 97.7% velocity and 97.9% flow errors. This supports investigating the
pressure-end treatment rather than attributing the full failure to a rotated
staircase wall alone. It does **not** establish the root cause: body forcing,
periodic topology, wall phase, and the absence of finite ends all changed. The
original pressure-port gates remain failed.

Pressure was an explanatory metric without a predeclared acceptance gate. The
finest oblique CPU case's maximum mean-centered pressure discrepancy from the
hydrostatic reference was approximately **0.062 Pa**; it did not decrease much
across the tested grids. It is not evidence of pressure convergence and needs
separate investigation. The maximum closed-domain mass drift was approximately
3.61e-5, within the declared 1e-4 limit.

All six CPU–Vulkan comparisons passed. The independent audit reconstructs
periodic topology, hydrostatic initialization, forced f64 first step, final
fields and mass, and the transient reference and its flow integral. The
[run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-wall-isolation-run.json),
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-wall-isolation-audit.json) and
[reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-wall-isolation-reports.json) preserve the results
and source hashes. Twelve processes completed in 3.07 s in total; the independent
audit used 3.26 s and approximately 672 MiB peak RSS on this machine. Raw
arrays, source snapshots, executable and logs are retained locally. This is a
synthetic control and does not validate anatomical ports or clinical use.
