# Static elastic cavity feedback benchmark

The opt-in `elastic-cavity` feature joins the existing fluid-field evaluator,
coplanar traction transfer, static elasticity solver, moving-volume trial and
cellwise geometric ledger in a small synthetic feedback problem. A unit fluid
cube presses against a unit solid slab. The slab's far face is fixed and its
transverse displacements are constrained. The fluid interface follows the
solid, and the other fluid boundary faces have zero normal swept volume for
this particular deformation.

The fluid pressure is a **lumped, uniform, compressible reference law**,
`p = p0 + B*(1/V - 1)`, with reference volume `1 m³`. `B` is the bulk modulus
at the reference volume; the tangent modulus changes with volume. A pressure
guess produces a reference-face traction and solid displacement, the resulting
fluid volume produces a new pressure, and a bounded relaxed iteration seeks
agreement. The unit duration used by the geometric trial is solely a geometric
parameter; the iterations do not represent physical time.

Acceptance requires the declared `1e-8 Pa` pressure residual, matching mapped
interface displacements, cellwise geometric conservation and a static work
identity. In this constrained slab, interface traction work, solid nodal load
work, twice the elastic strain energy and `p*(V-1)` agree within `1e-10 J`.
This identity is **not** a dynamic energy or power balance. The case is
immutable; a failed solve returns its error, completed iteration count and last
available pressure residual, rather than an accepted state.
The iteration rejects negative pressure guesses or targets, uses the existing
small-strain limit and does not automatically recover an inadmissible trial.
The zero velocity supplied to the field evaluator is used only to construct
this static pressure traction; it is not a moving-wall flow solution.
Cancellation callbacks must be observational; they must not perform external
side effects that an uncommitted calculation could not undo.

The [predeclared benchmark](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/static-elastic-cavity-plan.md) uses `E=1e6 Pa`,
`ν=0.3`, `p0=100 Pa` and `B=1e6 Pa`. A separate high-precision bisection audit
uses the analytical constrained-slab relation derived from
[linear isotropic elasticity](https://www.sandia.gov/files/sierra/SM_LAME_5_28/main/models/elastic.html):

| Pressure relaxation | Iterations | Independent pressure | Independent interface displacement | Pressure error |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 13 | 57.37809155 Pa | 4.26237252e-5 m | 1.05e-9 Pa |
| 1.0 | 78 | 57.37809155 Pa | 4.26237252e-5 m | 4.66e-9 Pa |

Zero-pressure and zero-bulk controls also match their analytical solutions.
Tests check nonconvergence, cancellation, invalid configurations and repeated
solves without changing the case. The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/static-elastic-cavity-audit.json)
records all four cases and numerical errors; the
[check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/static-elastic-cavity-checks.json) pins commands, source
hashes and two-toolchain results.

This is a **static** pressure–deformation feedback experiment, not an
incompressible or 3D fluid momentum solve, an evolving FSI simulation, a
realistic blood or tissue model, or clinical validation. Its pressure law,
unit-cube geometry, fixed reference traction and constraints are deliberately
simplified. Dynamic fluid inertia, moving-wall flow, temporal coupling
stability, interface power over time and anatomical validation remain open.

A later [resistive cavity transient](resistive-elastic-cavity.md) adds a
time-stepped lumped inflow and quasi-static wall with a separate work ledger;
the fluid-momentum and dynamic-solid limitations remain.
