# Resistive elastic cavity transient

The opt-in `elastic-cavity` feature now includes a time-stepped synthetic
model: a prescribed upstream pressure drives an incompressible lumped cavity
through a resistor, and the cavity's compliant wall is the existing static
tetrahedral elasticity case. A backward-Euler step finds a pressure that
balances resistor inflow with wall-induced cavity-volume change. Each bounded
pressure evaluation runs the actual traction, elastic and geometric components;
it does not substitute the analytical compliance used for verification.
This is a lumped-flow, quasi-static-wall model, not a 3D momentum or dynamic
solid solver. A resistance–compliance pressure response is a standard
component of [reduced cardiovascular models](https://pmc.ncbi.nlm.nih.gov/articles/PMC3361674/),
but these dimensions and parameters are synthetic.

`Model::initialize` returns a committed state. `Model::trial` borrows that
state, constructs a new candidate and exposes its diagnostics; only `commit`
turns the candidate into a state that can be advanced. A discarded or failed
trial leaves the original unchanged. States are tied to the model that created
them, and staged states cannot be advanced. Nonconvergence, invalid inputs,
work limits and cancellation return an error with the completed pressure
evaluation count and last available volume residual. Cancellation callbacks
must be observational and cannot undo external side effects.

The actual motion from the old deformed mesh to the candidate mesh is checked
cell by cell. For the kinematic consistency check, wall physical face flux is
set to the wall's swept volume and the inlet receives an equal opposite flux;
interior face fluxes are supplied by the existing conservative projection.
That projection is not a 3D fluid velocity or momentum solution. The model
separately reports and bounds the difference between wall swept volume and the
resistor's `q*dt`; it also checks preservation of a uniform passive scalar.

The per-step work ledger records upstream pressure work, resistor dissipation,
elastic strain-energy change and backward-Euler numerical dissipation. Its
residual is bounded at `1e-9 J` for this synthetic case. The numerical term is
reported explicitly; it is not physical tissue dissipation. This bookkeeping
does not establish a general fluid–structure energy balance.

The [predeclared verification](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/resistive-elastic-cavity-plan.md) compares a
20-to-100 Pa pressure transition against an independent RC solution with time
constant `0.0742857 s`:

| Step | Final pressure at 0.2 s | Error divided by 80 Pa |
| ---: | ---: | ---: |
| 0.020 s | 92.6263 Pa | 2.445% |
| 0.010 s | 93.6009 Pa | 1.226% |
| 0.005 s | 94.0911 Pa | 0.614% |

The analytical pressure is 94.5820 Pa. The two error ratios are 0.502 and
0.500, consistent with the expected first-order trend for these cases. Every
step also agrees with an independent backward-Euler recurrence to within
`2e-8 Pa`; reverse flow, equilibrium, split replay, staged-state rejection,
bounded failure and cancellation are tested. The
[independent history audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/resistive-elastic-cavity-audit.json)
records the full run, volume and energy checks, source hashes and a local
process measurement that includes Cargo setup. The
[check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/resistive-elastic-cavity-checks.json) contains the
two-toolchain regressions and exact commands.

Fluid inertia and momentum, time-dependent solid inertia, realistic wall
material, valves, anatomical geometry, temporal interface traction power and
clinical validation remain unimplemented. The prescribed upstream pressure is
constant during each step; input discontinuities must be aligned to step
boundaries. This synthetic result does not resolve the separate failed 3D
pressure-refinement benchmark.

A subsequent [closed reservoir coupling](closed-elastic-reservoir.md) replaces
the prescribed pressure source with an existing 0D compliant compartment and
checks combined volume and energy. The lumped-flow and quasi-static limitations
remain.
