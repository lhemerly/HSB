# Experimental closed tetrahedral–circuit coupling

The optional `tetra-rcr` feature also exposes `tetra_circuit`, which binds
each selected tetrahedral traction face to a compartment of an existing
`ClosedLoop`. All other exterior velocities are fixed to zero. Port traction
is `-P n`, using the compartment's endpoint pressure; positive outward fluid
flow adds volume to that compartment. Multiple ports may share a compartment.

Each step uses backward Euler for the circuit and the fluid. The fluid's
affine pressure response is probed once per port, then a bounded damped Newton
solve accounts for vascular compliance, time-varying chamber elastance, and
direction-dependent connection resistance. The final fluid solve is repeated
at the selected pressures. Each compartment's volume equation, summed circuit
volume and net fluid exchange are checked before a joint state can be
committed. Nonpositive volumes, an exhausted iteration budget, a failed
residual or cancellation reject the trial. The two domains share a clock and
each trial performs `port_count + 2` fluid solves.

The [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-circuit-plan.md) was exercised on a synthetic two-compartment
circuit with a vascular pressure law, a time-varying chamber and an asymmetric
connection. Tests check forward and reverse exchange, a valve-direction
change within a timestep, independently replayed fluid tractions, multi-step
conservation, rollback at the iteration limit, and dense/sparse agreement.
Against a 64-step numerical reference, endpoint volume differences for 4, 8
and 16 steps over 0.4 seconds were 0.002887, 0.001396 and 0.000609 m³. These
large synthetic volumes are test values, and the finer numerical result is
not independent physical validation.

This links rigid 3D flow to a closed 0D circuit; it does not yet connect the
1D network or service, supply moving-wall volume, solve converged nonlinear
Navier–Stokes, or establish anatomical or clinical accuracy. The earlier
failed Oseen accuracy gates remain failed. Pressure probes and absolute
volume tolerances require appropriate scaling for the chosen physical units.
