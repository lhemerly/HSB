# Closed reservoir and elastic cavity transient

The opt-in `elastic-cavity` feature now couples the synthetic quasi-static
elastic cavity to an existing **0D vascular compartment** through a resistor.
The reservoir's pressure comes from the existing linear pressure–volume law.
At each backward-Euler candidate, volume gained by the cavity is removed from
the reservoir before its pressure is evaluated. The cavity and reservoir are
committed together; rejected, cancelled or discarded trials leave the original
state unchanged. State objects are tied to their creating model.

The component retains the incremental moving-mesh and kinematic checks from the
[fixed-pressure cavity](resistive-elastic-cavity.md). Its interior face-flow
projection supports conservation checks; it is not a 3D momentum solution.
The closed ledger records both component volume changes and stored-energy
changes, resistor loss, and separate backward-Euler numerical dissipation for
the wall and reservoir. The resistor work is an **internal** exchange in this
closed model, not external source work. Invalid or nonpositive candidate
reservoir volumes and negative candidate pressures are rejected; there is no
automatic recovery from an inadmissible pressure bracket. Initialization also
checks that the requested reservoir pressure is representable by its volume.

For the [predeclared synthetic case](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/closed-elastic-reservoir-plan.md), the
independent two-compliance solution has equilibrium pressure `73.3333 Pa`,
time constant `0.0495238 s` and cavity pressure `72.3934 Pa` at `0.2 s`:

| Step | Simulated cavity pressure at 0.2 s | Error divided by 80 Pa |
| ---: | ---: | ---: |
| 0.020 s | 71.5394 Pa | 1.067% |
| 0.010 s | 71.9860 Pa | 0.509% |
| 0.005 s | 72.1954 Pa | 0.247% |

The observed refinement ratios are 0.477 and 0.486. All steps agree with an
independent backward-Euler recurrence within `2.7e-8 Pa`. The independent
full-history audit finds cumulative combined-energy residual below
`1.2e-12 J` in the three runs and checks total volume, pressure, resistor
transfer and the separate numerical terms. Reverse flow, equilibrium,
discarded and split trials, model identity, nonconvergence, invalid reservoir
states and cancellation immediately before acceptance are also tested.
The prior fixed-pressure trajectory was [replayed bit for bit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/resistive-fixed-pressure-replay.json)
after the shared pressure-step refactor.

The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/closed-elastic-reservoir-audit.json) records all histories,
analytical comparisons and a local process measurement including Cargo setup;
the [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/closed-elastic-reservoir-checks.json) contains
source hashes and two-toolchain regressions. Linear solid behavior follows
the [small-strain isotropic model](https://www.sandia.gov/files/sierra/SM_LAME_5_28/main/models/elastic.html).

This is a closed **two-compartment lumped-flow** experiment with a synthetic,
quasi-static solid. It has no 1D wave propagation, 3D fluid momentum, solid
inertia, cardiac activation, general fluid–structure dynamics or clinical
validation. The original 3D pressure-refinement failure remains unresolved.

A subsequent [synthetic 0D/1D circulation coupling](elastic-cavity-circulation.md)
adds a vessel to a related cavity experiment. Its frozen closed-reservoir
trajectory remains bit-identical, but the new network does not yet have the
complete energy ledger established for this two-compartment case.
