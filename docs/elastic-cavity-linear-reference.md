# Linear reference for the elastic cavity and 1D vessel

A separately implemented, linearized 1D pressure–flow system now provides an
approximate reference for the archived synthetic cavity/circulation grid study.
It includes the two vascular compliances, a direct resistor, endpoint
resistances and the analytical slab compliance. It assumes small vessel
perturbations and continuous cavity exchange; the production solver uses a
nonlinear tube law and discrete partitioned exchanges. This comparison therefore
does not establish accuracy for nonlinear flow or moving-wall 3D physics.

At four shared physical times, maximum errors relative to the 2048-cell
reference were:

| Production vessel cells | Pressure error / 0.5 Pa | Midpoint-flow error / 1e-7 m³/s |
| ---: | ---: | ---: |
| 16 | 3.233e-5 | 0.02717 |
| 32 | 2.095e-5 | 0.02274 |
| 64 | 1.882e-5 | 0.01622 |
| 128 | 1.882e-5 | 0.006195 |

All four cases meet the predeclared 0.05 limits, and the finest case has lower
maximum errors than the coarsest for both quantities. The pressure maximum
is unchanged at the last two grid sizes. The 32-to-64 adjacent production-flow
difference remains larger than its neighboring differences; this comparison
does not prove monotonic convergence, a spatial order, or a nonlinear error
bound. The linear wave travel time to the midpoint is `0.02302 s`; at the
0.02 s phase the reference midpoint flow is approximately zero while the
production grid estimates vary. That observation is consistent with a
wavefront-resolution effect but does not establish the cause of every
nonmonotonic difference.

The first [reference attempt](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-linear-reference-failed.json)
failed with nonfinite states because the explicit endpoint discretization added
a timescale not covered by the wave-CFL timestep; its report serialization also
failed. A [characteristic-boundary follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-characteristic-reference.json)
stayed finite but failed its unchanged midpoint-flow timestep gate and did not
produce a production comparison. Both failures are preserved.

A separately planned [smaller-timestep follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/elastic-cavity-reference-timestep-followup-plan.md)
passes all reference gates. Its 1024-to-2048-cell pressure and flow differences
are `4.16e-7` and `0.001280` on the declared scales; halving the 2048-cell
timestep changes midpoint flow by `1.38e-6`, below the fixed `1e-5` gate.
The earlier 512-to-1024 reference flow change is larger than the adjacent
changes, so even the reference's spatial trend is nonmonotonic. Its sampled
linear storage drift is below `2.3e-21 m³` on the four grids.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-reference-timestep-followup-audit.json)
recomputes the derivative with scalar equations, checks source and archived
trajectory hashes, and independently reconstructs the reported phase errors
and grid/timestep differences. It does not independently re-integrate the ODE.
The [run evidence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-reference-timestep-followup.json)
and [checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-reference-timestep-followup-checks.json)
include resource use, exact commands and selected hashes. The resource measurement
is one local run, not a performance distribution. The original 3D Beltrami
and rigid pressure-channel spatial failures remain unchanged; anatomical and
clinical validation and a complete network energy ledger remain open.
