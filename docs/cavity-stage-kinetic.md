# Stage-integrated port kinetic transport

The opt-in cavity stage-energy report now includes signed kinetic energy
transport through 1D vessel ports and total vessel-side transport: static
pressure work plus kinetic transport. The calculation uses each port's actual
tube law and density at the accepted Heun stages. Outward flow is positive;
inflow carries a negative sign. Kinetic transport is reported separately and
is not automatically assigned to 0D storage or resistor dissipation.

For the [predeclared synthetic case](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/cavity-stage-kinetic-plan.md), the
[audited](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/cavity-stage-kinetic-audit.json) 0.08 s totals are:

| Vessel-side quantity | Integrated work (J) |
| --- | ---: |
| Static-pressure work out | -3.92956e-10 |
| Signed kinetic transport out | 2.81745e-15 |
| Total transport out | -3.92953e-10 |

For comparison, trapezoids using only the outer exchange endpoints estimate
`-6.70482e-15 J` of kinetic transport. The stage and endpoint estimates have
opposite signs in this small term; the comparison does not identify the true
continuous integral or establish a general error bound. Both positive and
negative port flows occur in the recorded trajectory.

A separate one-substep test reconstructs both Heun boundary stages from volume
changes and checks the reported kinetic work in a two-segment network with
different tube areas and stiffnesses, both cavity-flow directions and reversed
segment orientation. It also checks that using the wrong tube area would give a
different answer. Equilibrium, rollback, cancellation, work limits, ordinary
trial parity and audit corruption checks pass. Six prior cavity trajectories,
including the earlier stage-work trajectory, were [replayed bit-for-bit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/cavity-stage-kinetic-replays.json).
The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/cavity-stage-kinetic-checks.json) contains commands,
selected source hashes and two-toolchain regressions; the hash list is not a
complete transitive dependency snapshot. Full synthetic trajectories and logs
remain in the local ignored `data/cavity-stage-kinetic-v1` directory.

The new term improves the 0D/1D interface accounting. It does not include
vessel-internal kinetic or elastic energy evolution, distributed viscous loss,
numerical dissipation, active chamber work or a complete fluid–wall power
balance. Those gaps, general 3D validation and clinical acceptance remain open.

A subsequent [accepted-stage vessel diagnostic](cavity-vessel-stage-energy.md)
adds vessel storage, viscous loss and work at all segment ends. It exposes a
signed unresolved vessel residual and does not establish a general coupled
energy balance.
