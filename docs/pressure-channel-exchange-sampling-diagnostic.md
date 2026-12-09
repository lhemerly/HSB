# Exchange-step sampling and initial-state diagnostic

The [512-cell exchange study](pressure-channel-circulation-exchange.md) passed
its frozen sensitivity limits, but pressure and channel-flow errors against the
linear reference increased as the step decreased. This [separately planned](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-circulation-exchange-diagnostic-plan.md)
diagnostic examines the already observed cases; it does not alter their verdict.
The [data record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-exchange-sampling-diagnostic.json)
contains every signed phase value, and an [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-exchange-sampling-audit.json)
recomputed the seed moments and comparisons.

At each endpoint, channel flow represents the previous exchange interval and is
compared to the reference at its midpoint. Those midpoint times differ between
step sizes: for the 0.03 s endpoint they are 0.02987805, 0.02993902 and
0.02996951 s. The pressure and vessel-port observations use the common endpoint
instead. Therefore part of a raw channel-flow difference across resolutions can
reflect comparing different physical times, not solely different simulations.

| Change in steps, CPU | Raw maximum | Reference midpoint-time change, maximum | Residual maximum |
| --- | ---: | ---: | ---: |
| 492 → 984 | 0.000867 | 0.000794 | 0.000627 |
| 984 → 1968 | 0.000339 | 0.000397 | 0.000347 |

All values use the declared `1e-7 m³/s` flow scale. For each phase and channel
port, the residual subtracts the reference flow change between the two
midpoints from the measured flow change. The three maxima in a row may occur at
different phases or ports; their ratios are **not** fractions of error
explained. For example, at 0.12 s the fine-pair outlet flow changes by
`+1.172e-11 m³/s`, while the reference changes by `-2.297e-11 m³/s` between
its two midpoint times. The residual is `+3.469e-11 m³/s`, larger than the raw
change because the two effects oppose one another. The same broad pattern
appears on Vulkan. This correction depends on the approximate linear reference;
it does not prove the nonlinear solution's instantaneous derivative.

The archived initial shifted populations differ between lattice timesteps.
After conversion using each timestep's physical scale, however, their initial
pressure and velocity fields match cell-by-cell at the precision of the array
calculation. Initial velocity is zero, and the largest interior pressure
mismatch against the prescribed linear profile is `7.18e-9 Pa`. A second
implementation reconstructed every cell independently from the binary f32
populations and matched array pressures within `5.56e-17 Pa`. Thus the differing
represented initial pressure and velocity moments do not explain the observed
step-to-step pressure trend; later rounding, boundary handling, collision,
compressibility and other discretization effects remain possible.

The observed increase in pressure and flow reference error is still unresolved.
These results do not establish a cause or a temporal convergence order, nor do
they resolve the original failed vessel and Beltrami gates. The diagnostic uses
one synthetic case and a linearized reference, not patient or clinical data.

A later [prescribed-pressure precision replay](pressure-channel-prescribed-precision.md)
shows the channel-flow error trend persists with f64 population evolution under
the saved f32 coupled pressure histories. It does not test f64 circuit feedback.
