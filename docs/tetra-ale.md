# Experimental tetrahedral mesh motion and fluid–structure coupling

`tetra_ale::Kinematics` constructs a topology-preserving endpoint mesh from
explicit vertex displacement over one linearly interpolated time interval.
It checks each cell's oriented Jacobian throughout the interval, including
interior extrema of its cubic determinant, and checks swept boundary volume
against the difference in mesh volumes. It retains the old mesh and rejects
invalid motion, endpoint geometry, failed volume checks, or cancellation.
The existing mesh admission does not prove that nonadjacent cells never
intersect, and this check does not add that proof.

`Kinematics::new_quadratic` accepts initial vertex velocity and endpoint
displacement, with endpoint velocity `2 * displacement / dt - initial_velocity`.
It checks the degree-six cell-Jacobian polynomial by bounded Bernstein
subdivision and integrates swept volume using three time quadrature points.
Its reported minimum Jacobian ratio is a numerical lower bound with a
floating-point safety margin, not an interval-arithmetic proof. A path that
cannot be resolved within its subdivision budget is rejected.

`Kinematics::trial_p2` maps an old P2 field by vertex and edge identity to the
endpoint model and supplies the corresponding P2 mesh velocity. The ALE
momentum step keeps the mapped old field in the time derivative and uses
`u_advecting - w_mesh` for convection; the Stokes form includes `-w_mesh`.
Boundary velocities and tractions are supplied explicitly. A lower-level
`trial_ale` also exists for callers that validate their own mapping and mesh
velocity. Neither interface solves for wall motion or couples it to mechanics.

The P2 fluid solver accepts either constant or face-local quadratic natural
traction in stationary Stokes/Navier–Stokes, backward-Euler and midpoint ALE
solves. Each quadratic face supplies six vectors in the order returned by
`boundary_face_velocity_nodes`: three vertices followed by edges 01, 02 and
12. Values may be discontinuous across faces. The load and its power are
integrated exactly for the P2 interpolants using the triangle mass matrix;
the existing constant-traction entry points remain available. The caller must
provide the traction for the selected viscous form and current geometry.

A manufactured plane Poiseuille flow supplies exact velocity on the non-port
faces and a physical Cauchy traction, including its tangential component, at
the two open ends. Independent volume and surface quadrature on two, three and
four subdivisions checks the assembled momentum residual, boundary load,
pressure and flow. Across those cases the maximum nodal velocity and pressure
errors are 2.81e-12 and 5.54e-12 respectively. Supplying pressure-only traction
instead solves a different boundary-value problem and does not reproduce that
manufactured field. The [source-pinned run](../../validation/tetra-p2-quadratic-traction-v1/run.json),
[independent audit](../../validation/tetra-p2-quadratic-traction-v1/audit.json)
and [constant-traction regression](../../validation/tetra-p2-quadratic-traction-v1/constant-regression.json)
retain the comparisons. This is a manufactured steady benchmark, not an
anatomical flow, full cardiac-cycle test or clinical validation.

`tetra_harmonic::extend` computes a P1 harmonic displacement field on the old
mesh from prescribed values at every exterior vertex. It uses bounded,
preconditioned conjugate gradients and checks the recomputed free-node
residual. Feed its displacement to `Kinematics::new` for the separate
trajectory and endpoint admission checks: harmonic extension alone does not
guarantee a valid mesh. An affine-motion test checks the interior displacement,
work limit, cancellation, and subsequent ALE admission.

With the coupling crate's `p2-surface-traction` feature, the existing
`FluidTractionTransfer` can sample a P2 velocity gradient and P1 pressure and
transfer fluid-on-solid force through the transpose of its surface
interpolation operator. It uses the natural stress corresponding to the P2
model's chosen viscous form: either `(mu * grad(u) - p I)n` or the symmetric
Newtonian Cauchy stress `(mu * (grad(u) + grad(u)^T) - p I)n`. The former
remains the default for compatibility with earlier results. The mapping and both meshes must describe the same
configuration, and pressure must use the intended structural reference. The
pointwise stress integral is not generally the discrete reaction at
velocity-constrained nodes. Exact quadratic-field and solved pressure/viscous
traction tests check nodal forces and the interpolation/force power identity.
These pieces alone do not establish a conservative two-way coupled solver.

`surface_overlap::CoplanarMortar` adds a fixed-reference P1 projection for
complete coplanar patches whose triangles cross. It uses the consistent fluid
surface mass matrix and the transpose of the same projection for integrated
forces. The mass solves have explicit per-call iteration and face/sample-visit
limits and report recomputed true residuals. Vector operations and construction
are outside that work counter; overlap construction has separate pair and
sample limits. With `p2-surface-traction`, constrained
P2 residuals can first be condensed to fluid vertices by splitting each edge
force equally between its endpoints. As in `SurfaceMotion`, this assigns the
whole reaction at nodes shared with other boundaries to the interface.

The operator measures the current gap over every reference-overlap triangle
and the opposition of its corresponding current face normals. The standalone
`tetra_p2_fsi::trial_mortar` admits the old, guessed and accepted geometries,
maps motion and velocity, transfers condensed reactions, and enforces a
caller-specified iteration-stage interface-power tolerance. It reserves a conservative bound
on per-call mortar work; construction and vector operations remain outside that
bound. Callers provide consistent old states and reference meshes. The separate
`tetra_p2_fsi_circulation::trial_mortar` also uses it for each circulation
pressure probe, reserving mortar work across all permitted probes. Mortar runs
retain their original volume baseline and a separate run-wide conservative
work ledger; failed continuation attempts reserve their configured worst-case
work. Continuation checks the assembled operator and structural reference
identity, ports, source profile and traction history. Mortar support does not check
nonadjacent self-intersection. A consistent
projection can overshoot: an exact crossed-square
example projects a nonnegative corner basis to a nodal value of -0.25. Tests
cover this case, nonnested 3/2 grids, affine reproduction, force and moment
balance, virtual work, geometry rejection and resource limits; the
[independent rational calculation](../../validation/surface-mortar-v1/rational-crossing.json)
records the small exact matrix example. A separate
[synthetic moving-trial audit](../../validation/mortar-fsi-v1/independent-final.json)
reconstructs the overlap projection and fluid momentum residual; it also
reports the accepted endpoint velocity and power differences, which are
distinct from the iteration-stage power gate. A separate
[synthetic circulation test](../../validation/mortar-circulation-v1/run.json)
exercises pressure probes, two direct steps, resource rejection and a separate
fluid/circuit replay. The [mortar run test](../../validation/mortar-run-v1/run.json)
also checks continuation identity and successful and failed retry accounting.
These checks do not establish a general
curved-interface or clinical FSI capability.

`tetra_p2_hydrostatic::initialize_mortar` and
`tetra_p2_steady_fsi::initialize_mortar` provide fixed-point initialization
using the same projection and condensed reactions. They admit the current gap
and normal opposition on each candidate and reserve four bounded mortar calls
per configured iteration. The hydrostatic path assumes uniform pressure and
zero fluid velocity; the steady path permits prescribed port pressures, forces
and stationary Stokes or Navier–Stokes flow. Both retain fixed non-interface
fluid boundaries and require the resulting loads to be supplied consistently
to subsequent steps. Construction and vector operations are outside the mortar
work reservation. The [synthetic initialization record](../../validation/mortar-initialization-v1/run.json)
includes hydrostatic and flowing restarts and a two-step circulation startup;
its recorded gap and solver tolerances are specific to those fixtures. On the
one-metre crossed patch, a 0.2 Pa hydrostatic case reports a 2.2e-6 m gap
under a 1e-5 m limit; a 1e-7 m limit rejects an intermediate candidate. The
millimetre-scale flow fixture requires a tighter structural linear-solve
tolerance than the default to reach its 1e-12 N initialization force limit.

The structural, P2 fluid and circulation components have [template-bound
restart bytes](structural-restart.md). The [FSI run checkpoint](tetra-fsi-checkpoint.md)
combines them with port-load history, interface binding and run budgets. Its
digest does not provide authentication or rollback protection.

`surface_motion::SurfaceMotion` builds a shared reference interpolation for
structural motion at fluid boundary vertices and traction quadrature. Each
selected fluid triangle must fit within a single structural triangle; vertex
weights shared between faces must define the same global structural
interpolant. The caller supplies the face correspondence and is responsible
for selecting the whole intended interface. On a new configuration the
operator verifies unchanged topology, interface gap and opposing normals
before constructing its current-geometry traction transfer. A split fluid
triangle against a coarser structural face is covered by tests for mapped
motion, integrated force and the discrete virtual-work identity. This does not
establish complete surface coverage, detect nonadjacent intersections, or
couple the structural and fluid timesteps.

The experimental `p2-fsi` feature adds a partitioned step over those pieces.
Each fixed-point candidate starts from the same old fluid and solid states,
extends the interface increment harmonically, admits the ALE trajectory,
solves fluid flow, transfers the discrete constrained-node momentum reaction,
and solves dynamic linear elasticity. At interface edges and vertices shared
with other boundary faces the whole nodal reaction is assigned to the
interface. Quadratic edge-node forces are split through the same linear
interpolation used for mesh motion. Only a converged candidate is returned.
Direct calls to `SurfaceMotion::p2_reactions` check fluid topology; callers
must separately validate the current solid configuration, gap, and normals.
Restart preserves fluid pressure and the prior momentum residual; the old
structural force is checked against old fluid and external loads. An initial
state must explicitly supply a physically consistent prior momentum residual:
it cannot be inferred from pressure and velocity alone.
The coupled path uses the quadratic trajectory: its initial interface mesh
velocity comes from the old solid velocity, and its endpoint value follows
from the candidate displacement. The old fluid and solid interface velocities
and the converged endpoint velocities must agree within the configured
tolerance. Other prescribed boundary motion is taken as constant velocity for
the step, and its initial no-slip velocity is checked too. Initial net fluid
boundary flux must satisfy the solver's tolerance. The result reports
displacement mismatch, solid energy residual,
fluid residuals, swept volume, endpoint velocity mismatch, and the transfer's
interface-power mismatch at the guessed endpoint velocity. The moving port
traction is a caller-supplied pressure times the current outward normal.

Backward Euler remains the default fluid time scheme. The optional midpoint
scheme evaluates fluid momentum, convection, body force, traction and mesh
velocity at the midpoint while enforcing incompressibility on the endpoint
velocity. It exchanges that midpoint reaction with the Newmark structure:
the structural endpoint load is chosen so its old/new average equals the
fluid midpoint load. Callers supply old and new port pressures; the midpoint
uses their average, and the returned step retains the new values for restart.
Midpoint pressure and reaction are extrapolated to form endpoint history;
those extrapolated values are not separately solved endpoint residuals. The
mesh equations are evaluated on the endpoint geometry, so this remains an
experimental temporal discretization rather than a general conservation proof.

The step retains the swept mesh volume for each boundary face. Its relative
face exchange uses the trapezoidal average of the old and new fluid fluxes
minus that swept volume; positive is outward. This is a time quadrature
approximation. Its value on an accelerating no-slip wall can be nonzero even
though physical wall leakage is zero. The separate port-only ledger compares
fluid volume change with exchange on natural-traction faces; it does not force
that balance or yet update a connected circulation. The step also reports the
difference between endpoint fluid-interface work and the structural
trapezoidal force work. That difference is not the complete coupled energy
residual.

The discrete coupled energy ledger includes changes in fluid kinetic and
solid kinetic-plus-strain energy, backward-Euler numerical dissipation,
viscous and convective work, pressure work, body and port work, the change in
old-field kinetic energy caused by mapping it to the new mesh, external solid
work, and the temporal interface-work mismatch. Non-interface constraint
reaction power and free-node momentum-residual power are reported separately.
The configured energy gate checks this discrete identity; including the
free-node residual and temporal mismatch means a small ledger residual alone
does not prove physical energy conservation or a small discretization error.

On a synthetic cube with a coarser elastic top wall and equal 0.2 Pa port
pressures, a fixed wall gives stationary flow; two coupled 0.01 s Stokes steps
produce nonzero wall displacement and fluid velocity, converge in eight and
nine iterations, and survive pressure-preserving restart. The first step's
maximum displacement is approximately 4.0e-8 m and its maximum fluid velocity
is 1.3e-5 m/s. Its endpoint wall-velocity discrepancy is about 1.7e-9 m/s,
within the configured 1e-8 m/s acceptance. These are
synthetic code checks, not a validated accuracy benchmark. The first step's
mapped interface-power mismatch is approximately 4.2e-22 W. This is a transfer
identity at the guessed endpoint velocity, not a full temporal energy balance.
The same fixture also exercises a nonlinear fluid step and its convection
defect gate. The [test log](../../validation/tetra-p2-fsi-v4/test.log) and
[run manifest](../../validation/tetra-p2-fsi-v4/run.json) record the earlier
quadratic-path test and selected source hashes; they predate the face-exchange
ledger and do not cover the complete dependency closure. The earlier
[v3 log](../../validation/tetra-p2-fsi-v3/test.log)
used a secant wall velocity, and [v1](../../validation/tetra-p2-fsi-v1/test.log)
used pointwise stress loading.

For a separate mixed-boundary nonlinear ALE manufactured case, an independent
volume and surface quadrature audit reconstructs every uncondensed momentum
residual. Its maximum difference from the reported nodal reactions was
1.43e-17 N, with a nonzero maximum constrained reaction of 0.005 N; the global
momentum balance differed by 6.94e-17 N. The frozen
[run](../../validation/tetra-p2-reaction-v1/run.json) and
[audit](../../validation/tetra-p2-reaction-v1/audit.json) retain this one-case
evidence. They do not establish conservation or convergence of the coupled
multistep calculation.

A separate accelerated-mesh manufactured flow audit checks endpoint mesh
velocity, nonlinear fluid momentum and independently integrated swept volume.
It also checks a non-affine motion by finding the extrema of each cell's
degree-six Jacobian polynomial independently. In that non-affine case, the
computed minimum ratio was 0.998975 and the implementation's lower bound was
0.997500; swept-volume disagreement was 2.99e-16 m³. The
[run](../../validation/tetra-ale-quadratic-v1/run.json) and
[audit](../../validation/tetra-ale-quadratic-v1/audit.json) retain these
synthetic checks, not a general convergence or safety proof.

For a 20 Pa linear pressure ramp over 0.04 s on the same synthetic geometry,
an independently reconstructed four-resolution study (2, 4, 8, 16 steps)
found decreasing successive differences in wall displacement, fluid velocity,
and fluid pressure. The accumulated absolute port-volume discrepancy fell
from 6.22e-11 to 8.82e-13 m³; endpoint-only flux quadrature fell from
2.12e-5 to 2.65e-6 m³ over the same cases. The accumulated difference between
endpoint fluid work and structural interface work fell from 5.00e-4 to
5.15e-5 J, still about 13% of the finest structural interface work. This
comparison identifies a remaining temporal-work discrepancy; it is not a
complete fluid–solid energy balance or an accuracy estimate against an exact
solution. In the finest case, independent quadrature reconstructs the
per-step discrete energy ledger with maximum balance residual 4.17e-18 J;
the accumulated backward-Euler dissipation is 6.24e-8 J and the temporal
interface-work mismatch is 5.15e-5 J. The
[run](../../validation/tetra-p2-fsi-refinement-v3/run.json) and
[independent audit](../../validation/tetra-p2-fsi-refinement-v3/audit.json)
contain the per-face, momentum-reaction and energy checks. These results
validate the stated discrete bookkeeping for this case, not continuum energy
conservation. An earlier exploratory 0.2 Pa
study failed its monotonic port-error check at a scale consistent with the
coupling tolerance; that [result](../../validation/tetra-p2-fsi-refinement-v0/audit.json)
is preserved without a source snapshot. A separate
[nonlinear manufactured-flow audit](../../validation/tetra-ale-quadratic-v2/audit.json)
also independently checks energy terms with nonzero body-force, traction and
convection work.

Both time schemes were then run on the same 20 Pa ramp, mesh, time grids and
binary. In the 16-step case, independently reconstructed accumulated
interface-work mismatch was 1.13e-11 J with midpoint, versus 5.15e-5 J with
backward Euler; the structural interface work was approximately 4.00e-4 J in
each case. Midpoint's discrete energy ledger has no backward-Euler numerical
dissipation term, while viscous, mesh-transport, pressure and residual terms
remain explicit. Its maximum per-step independently reconstructed ledger
residual was 4.29e-18 J. Successive fluid velocity and pressure differences
also decreased across the four time grids. The [comparison](../../validation/tetra-p2-fsi-schemes-v2/comparison.json),
[midpoint audit](../../validation/tetra-p2-fsi-schemes-v2/midpoint-audit.json),
and [backward-Euler audit](../../validation/tetra-p2-fsi-schemes-v2/backward-audit.json)
record this synthetic experiment; successive differences are not exact errors,
and this result does not establish general superiority or clinical validity.

Synthetic tests cover a translating constant field, a moving no-slip shear,
an expanding open domain with an affine nonlinear solution, zero-motion replay,
and rejection of a path that inverts cells between two valid endpoints. For
the expanding case, an independent quadrature audit found maximum velocity
error 2.05e-12 m/s, pressure error 3.34e-12 Pa, normalized momentum residual
5.41e-11, and weak-divergence residual 1.42e-13 m³/s. The independently
integrated swept-volume mismatch was 8.68e-16 m³ and the endpoint relative-flux
ledger mismatch was 2.26e-14 m³. That endpoint-flux ledger is specific to
this affine expansion; a general moving-boundary time integral requires its
own accounting. Solver tests and strict Clippy checks passed on Rust 1.88 and
1.95.

The [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-ale-plan.md), [run](../../validation/tetra-ale-v3/run.json),
[audit](../../validation/tetra-ale-v3/audit.json), and
[verification](../../validation/tetra-ale-verification-v3/verification.json)
retain the checked case and prior outcomes. The first v1 audit stopped on a
NumPy boolean JSON-serialization error and has no scientific verdict; v2 and
v3 use the corrected audit. The selected source snapshot is not a complete
dependency closure.

The experimental `p2-fsi-circulation` feature connects the moving P2
fluid–structure step to the 0D–1D circulation. It iterates port pressures while
replaying each trial from the same old states. By default, each port supplies a
linear source whose change equals the change in endpoint fluid flux relative
to mesh motion. Its mean is adjusted to preserve the calculated discrete
exchanged volume; consequently its endpoints can both differ from the
calculated endpoint fluxes by a common offset. A constant average source is
also available. The acceptance checks include the change in 3D fluid volume as
well as circulation volume. Neither source determines the true waveform, and
the relative exchange uses endpoint flux quadrature, so volume closure alone
does not establish physical wall impermeability.

The `tetra_p2_fsi_circulation::run` API advances a supplied sequence of
per-step inputs without recursive mesh ownership. It returns the final owned FSI
and circulation states plus bounded per-step diagnostics. All trial work starts from
immutable caller-owned inputs; a failure or cancellation returns no partial
run. A whole-run budget covers pressure probes, network evaluations and
substeps, and conservative FSI work charges based on the configured per-probe
maxima. A separate cumulative-volume tolerance is checked against the initial
fluid and circulation volumes after each step. The budget does not bound model
construction, allocation or wall-clock time, and the volume check is a
discrete ledger rather than a continuum conservation proof.

`continue_run` and `continue_run_observed` extend an owned run in memory
without resetting its original fluid/circulation volume baseline or aggregate
work budget. They check the reference fluid geometry, interface mapping and
tolerances, structural reference, port assignments, source profile and prior
traction-offset history. The caller may explicitly change other solver
options, and remains responsible for consistent external force histories.
On failure the earlier run remains available; an observer's external side
effects cannot be rolled back. Step records and usage are read-only through
accessors, and continuation retains at most 4,096 total step records. The
budget still excludes endpoint model construction, allocations and wall time;
the in-memory run is not a durable checkpoint.

`attempt_continue_observed` consumes an owned run and attempts one step while
retaining a state on failure. It requires room for the configured maximum FSI
probes and network work before starting. On success it records measured work;
on failure it returns the unchanged physical state and error, and conservatively
reserves the full attempt bound. `retry_reservations()` exposes these bounds
separately from measured `usage()`, and subsequent continuations subtract them
from the original aggregate limits. An attempt rejected before admission does
not consume a reservation. This enables a caller to decide whether and how to
retry; it does not select timesteps or establish temporal accuracy. Observer
side effects remain outside the transaction.
The coupled integration test exercises a rejected attempt, an accepted retry
with the original state and volume baseline, and a later preflight refusal
without an additional charge. The [test log](../../validation/tetra-p2-adaptive-v1/retry-integration-test.log)
records this synthetic check.

In a synthetic 1 ms preloaded startup, uninterrupted and split 10-step and
20-step runs produced identical exported states, records, loads and usage.
Independent reconstruction from each step's 0D volumes, 1D areas and 3D mesh
agrees with the cumulative ledger within 1.35e-18 m³, subject to floating-point
accounting. Tests also compare three batches with an uninterrupted run and
reject changed interface definitions, inconsistent traction histories and
exhausted aggregate budgets without mutating the previous run. The
[source-pinned run](../../validation/tetra-p2-run-continuation-v1/run.json)
and [20-step audit](../../validation/tetra-p2-run-continuation-v1/audit-20.json)
record the checks. These short synthetic runs do not establish full-cycle or
clinical accuracy.
In a synthetic midpoint test with 0.1 ms and 0.08 ms steps, the run matches
separately executed single steps exactly and restarts for a third step. The
two-step run used eight FSI and network evaluations and eight accepted network
substeps across those probes; its final cumulative volume change was
-1.83e-20 m³. Tests cover variable steps, work-limit rejection, an invalid
later input, and cancellation after the first step with the original states
unchanged. The [verification record](../../validation/tetra-p2-fsi-circulation-run-v1/run.json)
contains the commands and workspace-source hashes. This one synthetic case
does not validate an anatomical or full-cycle workflow.

A previous constant-source two-step synthetic test exercises midpoint restart, pressure matching,
rollback, an independently constructed circulation replay and an FSI replay.
For the first 0.1 ms step, the maximum pressure residual was 2.19e-10 Pa and
the combined volume change was -4.51e-20 m³; the two exchanged port volumes
were -1.40e-15 and 6.05e-16 m³. The test uses a 1e-18 m³ acceptance tolerance
for the volume checks. This small case does not establish accuracy
for physiological pressure waveforms. Its [run](../../validation/tetra-p2-fsi-circulation-v1/run.json)
records the test output and selected source hashes.

The current test also independently replays the linear-source circulation,
checks its integrated source and endpoint-flux difference, and compares it
with the constant-source option. A separate 0.4 ms synthetic startup study
ran both profiles at 1, 2, 4, 8 and 16 steps. With a structural absolute force
tolerance of 1e-16 N, a harmonic absolute residual tolerance of 1e-25 m²,
and up to 50 FSI iterations, all cases completed and their discrete pressure
and volume ledger checks passed. The maximum combined-volume change per step
was 8.84e-20 m³. However, successive differences were not strictly decreasing
for any of the reported fluid, structure or circulation fields in either
profile. For example, the linear-profile maximum fluid-velocity differences
between successive resolutions were 4.33e-5, 3.73e-5, 6.38e-6 and 3.72e-5 m/s.
These differences are not exact errors, and the study does not establish
time convergence or physiological accuracy. Its [run](../../validation/tetra-p2-fsi-circulation-waveforms-v2/run.json),
[results](../../validation/tetra-p2-fsi-circulation-waveforms-v2/study.json)
and [ledger and comparison audit](../../validation/tetra-p2-fsi-circulation-waveforms-v2/audit.json)
record this experiment. The recorded hashes cover workspace Rust sources and
manifests, but not the contents of third-party dependencies.

An earlier study with the original inner tolerances and 25 FSI iterations
failed at the 16-step constant-profile case; its [failed run](../../validation/tetra-p2-fsi-circulation-waveforms-v1/run.json)
is preserved. The 16-step case also failed in exploratory runs with smaller
fixed relaxation, and with adaptive relaxation; tightening the harmonic
tolerance alone did not resolve it. With both the harmonic and structural
tolerances tightened, the existing fixed-relaxation method completed that
case. This identifies tolerance sensitivity in the fixture without isolating a
single cause or establishing robust convergence.

An isolation study separates part of the earlier non-monotonic behavior. The
same 0D–1D startup with no 3D source produces a 0.00218175 Pa change between
the 4- and 8-outer-step cases, compared with 0.00218168 Pa in the coupled
study. The 1-, 2- and 4-outer-step controls all take the same four internal
network steps; the finer outer intervals also shorten the network steps. When
the network maximum step is set to 25 µs, all five coupled resolutions take
16 network steps, and the successive circulation-pressure differences decrease.
This explains that particular pressure jump in this fixture, not the remaining
3D and wall differences.

With that common network limit, backward Euler's successive fluid-velocity
and fluid-pressure differences decrease across the five grids, while midpoint's
do not; wall-displacement differences are non-monotonic for both. A further
midpoint study at 8, 16, 32 and 64 steps with a 6.25 µs network limit shows
decreasing successive fluid-velocity differences, but fluid-pressure and wall-
displacement differences remain non-monotonic. Floating-point interval
boundaries produced 67, 69, 73 and 64 accepted network steps respectively.
Midpoint endpoint pressure follows the documented extrapolation from its prior
endpoint and solved stage; the pressure histories show larger endpoint than
stage second differences in some cases, but do not establish extrapolation as
the cause of the remaining behavior. These synthetic comparisons are not
exact errors. The [isolation record](../../validation/tetra-p2-fsi-isolation-v1/run.json),
[audit](../../validation/tetra-p2-fsi-isolation-v1/audit.json) and per-step
histories retain the control, both schemes and the fine-grid cases.

`DynamicBody::angular_frequency_upper_bound_rad_s` now provides a bounded-work
structural time-scale diagnostic. It bounds the free-DOF lumped-mass elastic
eigenvalues using absolute row sums of element contributions; cancellation
between elements can make it conservative. The bound is mathematical in exact
arithmetic and is not interval-certified against floating-point rounding. It
excludes fluid added mass, damping and nonlinear material behavior, so it is
not a stability or accuracy guarantee for the coupled system.

For the synthetic wall above, an independently assembled dense dry structural
eigenproblem found periods from 39.5 to 133 µs. Its largest angular frequency
was 1.59e5 rad/s, below the reported 2.04e5 rad/s structural bound. The
0.4 ms study's 8-, 16-, 32- and 64-step intervals would give approximately
0.8, 1.6, 3.2 and 6.3 steps per shortest *dry* period respectively. Projecting
the three successive coupled displacement differences onto these dry modes
identified the same 75.6 µs mode as the largest component, accounting for
43%, 48% and 64% of their squared mass-weighted norms. Those projections
identify a relevant structural time scale; dry modes are not coupled FSI modes,
and they do not prove the cause of the observed non-monotonicity. The
[run](../../validation/tetra-p2-fsi-structural-frequency-v1/run.json) and
[independent assembly and modal audit](../../validation/tetra-p2-fsi-structural-frequency-v1/audit.json)
retain the matrices, eigenproblem checks and prior-source comparison.

The same 0.4 ms startup was extended to 32, 64, 128 and 256 midpoint steps
with a common 1.5625 µs network step limit. Successive maximum differences
decreased on these three refinements for every reported fluid, wall and
circulation field. For example, fluid-velocity differences were 9.39e-6,
2.29e-6 and 4.69e-7 m/s, and fluid-pressure differences were 0.104, 0.0421
and 0.0107 Pa. Wall-displacement differences were 5.94e-11, 2.11e-11 and
8.07e-12 m. The largest per-step pressure residual was 7.18e-12 Pa and the
largest combined-volume change was 1.19e-19 m³. These are successive
differences, not exact errors or a proof of asymptotic order; the fixture,
short startup and earlier coarser-grid non-monotonicity remain important
limits. The 32-, 64-, 128- and 256-step cases used 281, 305, 304 and 256
accepted network steps respectively, including short steps from floating-point
interval boundaries.

The refinement driver now advances owned states iteratively. Its 8-step
result exactly matches the previously archived recursive-driver result. The
[run record](../../validation/tetra-p2-fsi-fine-refinement-v1/run.json) and
[audit](../../validation/tetra-p2-fsi-fine-refinement-v1/audit.json) retain the
fine-grid histories, ledger checks, modal projections and selected-source
provenance. They do not establish full-cycle, anatomical or clinical validity.

A separate synthetic startup attaches the moving 3D segment in parallel with
the existing 1D vessel between the left-ventricular and systemic compartments
of an eight-compartment, time-varying cardiac circuit. This adds a segment; it
does not replace a chamber or represent an anatomical vessel. The initial port
pressures are approximately 664 and 11,999 Pa. A fixed artificial body force of
1.13e7 N/m³ balances the initial linear fluid-pressure gradient, while the
solid starts undeformed under the transferred load. Independent volume and
surface quadrature reconstructs the initial uncondensed momentum residual to
3.58e-18 N and the transferred structural force to 9.54e-18 N; the maximum
initial fluid reaction is 7.64e-4 N.

Backward-Euler runs of the same 0.1 ms startup with 10, 20, 40 and 80 steps
used a 1.25 µs network step limit. Successive differences decreased in all
reported fields, but the finest fluid-pressure difference was still 220 Pa;
these are not exact errors. Across the runs, the largest reported pressure
matching residual was 2.00e-11 Pa and the largest cumulative volume change was
3.71e-16 m³. The subsequent energy residuals are solver-reported discrete
ledger values, not an independent continuum energy audit. The ventricular
elastance changes during this interval, which is only 0.0125% of its synthetic
0.8 s cycle. The [run](../../validation/tetra-p2-fsi-cardiac-startup-v1/run.json)
and [audit](../../validation/tetra-p2-fsi-cardiac-startup-v1/audit.json) retain
the initial-load reconstruction and refinement results. The artificial force,
parallel topology, short startup and lack of anatomical or patient validation
limit the interpretation.

For multiscale topologies, `ClosedLoop::new_components` can explicitly
construct a 0D graph with separate components. The original `ClosedLoop::new`
still requires its 0D graph to be connected. `Circulation::new` checks that
an initially disconnected 0D graph is connected by the supplied open 1D
segments and bindings. For a connection supplied by a 3D domain,
`Circulation::new_with_external_links` accepts a declared tree of up to seven
links connecting two to eight compartments and checks the combined 0D–1D–3D
graph. The resulting circulation cannot advance independently: moving P2 FSI
must bind exactly those compartments and verify that the fluid cells are
connected across full faces. The declaration remains pending after each step,
including on restart; the other circulation adapters reject it. An endpoint
with no intrinsic 0D or 1D conductance is permitted when declared, but its
external exchange has no independent 0D stability bound. Domain connectivity
is checked on each step and is not included in the FSI work counters.
`without_connection_for_external_replacement` removes a unique
direct 0D connection and returns its original endpoints and resistance. It
rejects parallel direct 0D connections between those endpoints; callers must
still bind the external model to the returned endpoints. Connectivity is
checked at construction and is not a guarantee after later restrictions.

At time zero, `Circulation::rebalance_initial_total_volume` can adjust one
explicitly selected 0D compartment so that the 0D–1D circulation plus a
caller-supplied external fluid volume matches a chosen total. It returns a
new circulation, the signed adjustment and residual; it does not mutate the
source or perform a physical transfer. The caller must supply the combined
volume of all external domains and identify every compartment whose pressure
must remain unchanged, including the 3D ports. The method rejects an exhausted
donor, changed protected pressure, invalid accounting or a nonzero clock.
Repeated requests for the same target are a no-op once within tolerance.
This configuration operation does not infer anatomy or calibrate blood volume.

In a further synthetic startup, the helper removes the 0D pulmonary-artery
to pulmonary-vein connection (compartments 5 and 6), and the moving 3D
segment connects those endpoints. The retained 1D systemic vessel connects the
two resulting 0D components. An independent graph check found the combined
0D–1D graph connected with no cycle before adding the 3D segment, and one
cycle afterward; no direct 0D edge remains between the replaced endpoints.
The initial 3D port pressures are approximately 2,000 and 800 Pa. Independent
quadrature reconstructs the initial fluid momentum residual within
6.24e-19 N and the transferred solid force within 1.47e-18 N; a separate
[port-geometry check](../../validation/tetra-p2-fsi-cardiac-replacement-v1/port-geometry-audit.json)
checks the two face groups and initial tractions.

For the same 0.1 ms interval with 10, 20, 40 and 80 backward-Euler steps,
successive differences decreased in all reported fields. Fluid-pressure
differences were 161, 89.4 and 49.5 Pa; the largest pressure-matching residual
was 6.83e-13 Pa and the largest cumulative volume change was 1.54e-17 m³.
These are discrete checks and successive differences, not exact errors. The
3D fluid adds 1e-9 m³ to the original circuit's initial volume, and the fixture
does not match the removed resistor's resistance or initial flow. Its square
geometry and artificial body force are not anatomical or physiological. The
[run](../../validation/tetra-p2-fsi-cardiac-replacement-v1/run.json),
[audit](../../validation/tetra-p2-fsi-cardiac-replacement-v1/audit.json), and
selected source snapshot retain the synthetic evidence; full-cycle and
patient-specific validation remain open.

The declared-link path is also exercised with the same eight-compartment
circuit after removing that 0D connection, but with both ends of the 1D
vessel bound to compartment 0. The 0D–1D graph has two components until the
declared 3D link connects compartments 5 and 6. Independent graph, initial
port geometry and traction, fluid residual, and structural-load checks are
recorded with the four 0.1 ms refinements in the
[run](../../validation/tetra-p2-fsi-external-bridge-v1/run.json) and
[audit](../../validation/tetra-p2-fsi-external-bridge-v1/audit.json).
This is a topology and short-transient fixture: the 3D link is a graph bridge,
so it does not lie on a closed flow cycle, and the artificial 1D loop is not
physiological. The added 1e-9 m³ fluid volume, square geometry, artificial
balancing force and lack of resistance or flow matching also limit its use.
Separate two- and three-port tests exercise transfer to compartments with no
other 0D or 1D connection and restart with the link declaration retained.

The `replacement-rest` startup instead equalizes the initial pressures of
compartments 5 and 6 by redistributing their existing blood volume according
to their synthetic compliances, and applies zero fluid body force. The fluid
starts at rest with a uniform pressure; the 3D segment replaces the 0D edge
and closes a cycle in the combined graph. This avoids the artificial force in
the earlier fixtures, but the solid still starts undeformed under pressure and
accelerates, so its initial state is not static equilibrium. The initial 3D
fluid volume is added to the circuit, and neither resistance nor flow is
matched to the removed 0D element. Its square geometry is not anatomical.
In 1 ms runs with 10, 20, 40 and 80 backward-Euler steps, the circuit develops
a 1.59 Pa port-pressure difference. Fluid-pressure successive differences are
238, 54.7 and 16.1 Pa; the circuit-pressure differences are below 0.5 µPa but
are not strictly decreasing. These differences are not exact errors. Some
steps have opposite-signed integrated exchanges at the two ports; that does
not establish the instantaneous waveform. The largest reported pressure
matching residual is 4.89e-12 Pa and cumulative volume change is 1.44e-15 m³.
The [run record](../../validation/tetra-p2-fsi-cardiac-rest-v1/run.json) and
[independent audit](../../validation/tetra-p2-fsi-cardiac-rest-v1/audit.json)
include the initial force and graph checks, source snapshot, and full
refinement results. This is 0.125% of the synthetic cardiac period and does
not establish full-cycle, spatial or physiological accuracy.

The `replacement-equilibrium` fixture starts from the same equal pulmonary
pressures and zero body force, but iterates a static small-strain solid solve
with the pressure reaction on the deformed fluid mesh. Harmonic extension
moves the fluid interior; the interface mapping stays tied to its reference
geometry. An independent element calculation finds a maximum free solid-force
residual of 5.70e-17 N after five iterations. The maximum initial solid
acceleration is 1.29e-9 m/s², and independent fluid quadrature reconstructs
the initial momentum residual within 3.73e-19 N.

For the same 1 ms interval, 10, 20, 40 and 80 steps all show opposite-signed
integrated exchange at the two ports. Fluid-pressure successive differences
are 0.00133, 0.000841 and 0.000592 Pa; solid-displacement differences are not
monotonic. The largest reported pressure-matching residual is 8.65e-12 Pa and
the cumulative volume change is 4.23e-18 m³. This is a different initial state
from the undeformed-wall run above; the smaller differences do not establish
an exact error or general solver accuracy. The [run record](../../validation/tetra-p2-fsi-cardiac-equilibrium-v1/run.json)
and [audit](../../validation/tetra-p2-fsi-cardiac-equilibrium-v1/audit.json)
include the independent solid, fluid, graph and port checks. The initialized
fluid adds approximately 1.0006e-9 m³ to the 0D–1D volume; resistance, flow,
geometry and patient parameters remain uncalibrated. The equilibrium builder
is now available through `tetra_p2_hydrostatic::initialize`. It accepts a
reference P2 model with selected traction faces, a `SurfaceMotion`, the
matching `DynamicBody`, one uniform pressure and a constant external nodal
solid load. It returns a deformed fluid mesh, a solid state, and a method to
construct the zero-velocity fluid state on that exact mesh. It checks the
interface, free solid-force residual and fluid/solid mesh motion, and rejects
nonconvergence, cancellation and exhausted admitted work. The body must have
constraints sufficient for a static solve; the caller must ensure that the
uniform pressure matches the connected circuit ports. The initializer assumes
zero fluid body force and does not solve a nonuniform-pressure or flowing
initial state. Model and topology construction are not included in its
structural and harmonic cell-application budgets. Its relative force tolerance
is scaled by loads on free degrees of freedom, so a large support reaction
cannot hide an unbalanced free load.

The [public-API run](../../validation/tetra-p2-hydrostatic-api-v2/run.json)
repeats the four synthetic cardiac cases and retains the
[independent force and topology audit](../../validation/tetra-p2-hydrostatic-api-v2/audit.json).
The largest final fluid-pressure difference from the earlier example-specific
prototype is 2.61e-10 Pa. A separate transformed-geometry test covers an
external load, pressure reversal, static FSI restart, invalid references,
work limits and cancellation. The record also preserves a failed pre-fix
support-load regression followed by its passing corrected test. These checks
do not establish a flowing or nonuniform-pressure initialization.

`tetra_p2::Model::steady_stokes` now solves the stationary P2/P1 Stokes
equations with the transient mass term removed. It returns a time-zero state
and the uncondensed steady momentum residual, without a transient energy
ledger. Its natural boundary traction uses `(μ∇u − pI)n`; physical stress
interpretation and inlet/outlet effects require validation. The experimental
`tetra_p2_steady_fsi::initialize` uses this solve on
each candidate mesh with per-face pressures, optional P2 nodal fluid body force,
and a constant external solid load. It iterates the resulting interface load
and static solid displacement, checks both mesh motions and free solid-force
balance, and retains the initial fluid velocity, pressure and reaction for an
FSI restart. Fluid body forces are carried by P2 node identity as the mesh
moves. The returned fluid state must be rebuilt on the exact initialized mesh
with the same viscosity and traction faces; callers must supply the recorded
pressures and forces to the subsequent step. Sparse, structural and harmonic
work are admitted conservatively; model and topology construction are not
included in those budgets. Convection is omitted, and matching to a connected
0D–1D circuit remains the caller's responsibility.

A synthetic square-duct check compares the steady solve with a converged
Fourier-series flow reference. On two, three and four subdivisions, outlet
flow errors fall from 4.98% to 1.25% to 0.456%; independent momentum,
reaction and weak-divergence checks pass. A separate 1 ms cardiac startup
replaces the 0D pulmonary connection, redistributes its initial blood volume
to impose a 1 Pa port-pressure difference, and initializes the moving 3D
segment with nonzero steady Stokes flow and zero body force. Independent
quadrature finds initial port flows of approximately ±8.36e-9 m³/s and a
free solid-force residual of 5.72e-17 N. The pressure prescribed through a
natural traction is not assumed to equal the pointwise pressure trace.
Fluid-pressure successive differences over 10, 20, 40 and 80 steps decrease
to 0.000592 Pa, while solid-displacement differences are not monotonic.
These differences are not exact errors. The initial indicative Reynolds
number based on maximum velocity component and 1 mm length is about 5, so
neglecting convection is a material modeling limitation. The short interval,
square geometry, added fluid volume, unmatched removed resistance and lack of
patient calibration preclude full-cycle, anatomical or clinical claims.
The [source-pinned run](../../validation/tetra-p2-steady-flow-v2/run.json),
[duct audit](../../validation/tetra-p2-steady-flow-v2/duct-audit.json), and
[cardiac audit](../../validation/tetra-p2-steady-flow-v2/cardiac-audit.json)
retain the cases and independent reconstructions. Steady duct exports use a
separate schema with no timestep; the prior transient export remains intact.

The P2 solver also exposes `steady_navier_stokes`, which removes the
transient mass term and applies the bounded nonlinear Picard iteration to
convection. `tetra_p2_steady_fsi::FluidMode::NavierStokes` uses it for each
candidate fluid–structure configuration. Sparse-work admission includes the
maximum Picard solves for every outer iteration, and the resulting initial
fluid state requires the original density as well as viscosity and traction
faces. With the default outer and nonlinear iteration limits and the default
per-solve sparse cap, the conservative admission bound exceeds the default
total sparse-work budget; callers must choose a suitable budget or tighter
iteration limits. A manufactured affine flow checks nonzero convection and a nonlinear
transient restart; a separate coupled test checks the stationary FSI restart,
density mismatch and work-budget rejection. Picard starts from zero velocity;
convergence, uniqueness and high-Reynolds-number robustness are not established.

The `replacement-nonlinear` cardiac fixture uses the same synthetic 1 Pa
initial pressure difference as `replacement-flow`, but includes convection
in the initial solve and subsequent moving FSI steps. Independent quadrature
reconstructs initial nonlinear momentum and weak continuity. In the
exploratory 1 ms comparison, the initial velocity differs by about 0.22% in
relative L2 norm and the initial outlet flow by about 0.027% from the Stokes
case. Fields are compared at corresponding nodes on slightly different
deformed meshes. These are fixture-specific differences, not estimates of
general accuracy. In 10, 20, 40 and 80 steps the fluid-pressure successive
differences decrease to 0.000573 Pa; solid-displacement differences are not
monotonic. The independently reconstructed initial free momentum residual is
3.57e-15 N and maximum weak divergence is 5.94e-25 m³/s. The
[source-pinned run](../../validation/tetra-p2-steady-navier-fsi-v1/run.json),
[audit](../../validation/tetra-p2-steady-navier-fsi-v1/audit.json) and
[Stokes comparison](../../validation/tetra-p2-steady-navier-fsi-v1/stokes-comparison.json)
retain the four cases, accepted-step defect checks and source snapshots.
The mesh is coarse, the 0D and 3D parameters remain
uncalibrated, and the run does not establish a full cardiac cycle or clinical
validity. The natural traction remains `(μ∇u − pI)n`.

The P2 model now also supports `ViscousForm::SymmetricGradient`, with the
corresponding Cauchy natural traction, momentum reaction and viscous-energy
accounting. The form is carried through the stationary initializer and moving
FSI restart; restoring either state with the wrong form is rejected. A
manufactured shear field checks physical mixed-boundary traction and its
viscous power, while rigid rotation checks zero symmetric viscous dissipation.
The same fields remain stationary under backward Euler and midpoint steps.

The `replacement-cauchy` fixture applies this form to the balanced nonlinear
startup. Independent quadrature reconstructs the initial momentum residual and
interface forces, and independently checks every recorded wall-shear sample.
Across 10, 20, 40 and 80 steps over 1 ms, fluid-pressure successive differences
decrease to 0.000610 Pa; solid-displacement differences are not monotonic.
These differences are not exact errors. Compared with the earlier
vector-Laplacian fixture, initial velocity differs by about 9.5% in relative
L2 norm at corresponding nodes on separately deformed meshes. This is a
fixture-specific formulation comparison, not proof that either solution is
accurate. The [source-pinned run](../../validation/tetra-p2-cauchy-fsi-v1/run.json),
[momentum and volume audit](../../validation/tetra-p2-cauchy-fsi-v1/audit.json),
and [formulation comparison](../../validation/tetra-p2-cauchy-fsi-v1/comparison.json)
retain the results. This remains a short synthetic case on a coarse mesh;
spatial convergence, a full cardiac cycle and clinical validity are not established.

`tetra_p2_fsi::PortTractionOffsets` extends the coupled path with an additional
face-local quadratic traction history. Its vectors are in world coordinates,
in the port face and P2-node order of the fluid model, and may have normal as
well as tangential components. They are added to the isotropic circuit-pressure
traction on the current candidate mesh. Backward Euler uses the endpoint values;
midpoint uses the arithmetic average of the supplied old and endpoint values,
with the same candidate-geometry convention used by the existing pressure
load. The endpoint values are retained by the FSI step. A multi-step circulation
run rejects a mismatch with the previous accepted endpoint; the caller is
responsible for the initial old history and for correspondence across a manual
restart. These are externally prescribed loads: the pressure matcher varies the
isotropic pressure, not the offsets, and does not establish a closed energetic
model for whatever supplies them.

The stationary FSI initializer also accepts these face-local offsets, carries
them by face and node identity while iterating the deformed geometry, and
retains them with the equilibrium. The caller can use the retained values as
the old endpoint of a subsequent dynamic step. As with body force and port
pressure, a manually assembled restart must supply the same actual load
history; a fluid state alone cannot certify that history.

The `replacement-cauchy-preloaded` synthetic fixture initializes under a
nonuniform 0.05 Pa port load, then ramps it to 0.075 Pa during a 1 ms coupled
startup. An independent reconstruction checks the initial momentum and
interface forces and every accepted transient momentum equation across 10,
20, 40 and 80 steps. In a separate 0.1 ms FSI-only restart with the initial
load held constant, the maximum velocity change is 5.6e-11 m/s and the
independently reconstructed nodal momentum residual differs by 4.1e-19 N.
The pressure-only fixture retains its earlier initial and final states in a
regression replay. The [source-pinned run](../../validation/tetra-p2-preloaded-traction-v1/run.json),
[startup audit](../../validation/tetra-p2-preloaded-traction-v1/startup-audit.json),
[port-load audit](../../validation/tetra-p2-preloaded-traction-v1/port-audit.json)
and [held-load restart audit](../../validation/tetra-p2-preloaded-traction-v1/restart-audit.json)
record the inputs and results. The held-load test does not include circulation;
the short coupled refinement remains nonmonotonic in solid displacement and
velocity and does not establish spatial, full-cycle or clinical accuracy.

The fixture also accepts a `tight-fsi` flag for a tolerance-sensitivity study.
It keeps the initial state and fluid solver settings fixed, changes the
absolute FSI displacement tolerance from 1e-13 m to 1e-16 m, sets the relative
displacement tolerance to zero, and tightens the interface-velocity tolerance
from 1e-7 to 1e-10 m/s. At 80 steps the accepted displacement residual reaches
at most 9.85e-17 m, versus 5.13e-13 m with the standard settings. Tight
solid-displacement successive differences over 10, 20, 40 and 80 steps are
5.75e-12, 9.04e-13 and 6.93e-13 m; the standard sequence reverses at the
finest comparison. Solid-velocity differences also decrease in the tight
sequence. These differences are not exact errors, and the comparison does not
isolate which of the two tightened tolerances caused the change.

The accepted 80-step FSI iterations range from 10–14 under the tight settings
and 1–3 under the standard settings. In these single CPU observations the two
80-step commands took 204 s and 57 s respectively; this is not a benchmark
distribution or a full-cycle performance claim. Independent momentum,
traction, volume and held-load audits passed for the tight cases. The
[source-pinned run](../../validation/tetra-p2-fsi-tolerance-v1/run.json) and
[tolerance comparison](../../validation/tetra-p2-fsi-tolerance-v1/tolerance-audit.json)
retain the four cases and paired standard results. Spatial and clinical
validity, full-cycle behavior and temporal accuracy beyond this sequence remain
unproven.

`RelaxationStrategy::Aitken` optionally adjusts the FSI displacement update
from successive fixed-point residuals. The caller supplies positive bounds
no greater than one and an initial factor within those bounds. An unresolved
or non-finite estimate retains the previous factor. Fixed relaxation remains
the default. Both strategies use the same displacement, interface-velocity,
geometry and energy acceptance checks; neither guarantees convergence for an
arbitrary coupled problem. The per-iteration vector operations and storage
are outside the existing sparse and structural work counters.

On the same tight 1 ms preloaded fixture and 10, 20, 40 and 80 timesteps,
bounded Aitken and fixed relaxation pass the same checks and produce close,
but not identical, final fields. At 80 steps, their maximum final pressure
difference is 2.34e-7 Pa and solid-displacement difference is 1.95e-16 m;
these paired differences are not exact errors. Accepted FSI iterations range
from 5–8 with Aitken and 10–14 with fixed relaxation. The individual 80-step
CPU commands took 103 s and 204 s, respectively, in separate runs; these are
single observations, not a performance distribution or full-cycle claim.
Independent momentum, port-load and held-restart audits passed. The
[source-pinned run](../../validation/tetra-p2-fsi-aitken-v1/run.json),
[paired audit](../../validation/tetra-p2-fsi-aitken-v1/aitken-audit.json)
and [fixed-path regression](../../validation/tetra-p2-fsi-aitken-fixed-check-v1/audit.json)
retain the comparisons. Full-cycle, spatial and clinical validation remain open.

The cardiac example also accepts an explicit `long` flag after the topology
mode. It permits at most 0.8 s, 1,600 steps and a 1 ms step size; whole-run
work limits scale in bounded 256-step increments. Its progress messages refer
to provisional steps: a failed run produces no committed result. The optional
`nonlinear-32` flag doubles the nonlinear solve limit and corresponding
conservative work admissions, without changing the nonlinear defect
tolerance. `wide-gmres` changes the restart width from 40 to 128 while
retaining the same 4,000-iteration and true-residual limits. GMRES vector
storage and orthogonalization are not included in sparse coefficient-visit
budgets. Both flags require `long`. For example:

```sh
cargo +1.88.0 run --release -p hemo-coupling --features p2-fsi-circulation \
  --example tetra_p2_fsi_cardiac_startup -- output.json 40 0.02 \
  replacement-cauchy-preloaded tight-fsi aitken long
```

The example also accepts either `fluid-grid-3` or `fluid-grid-4` to use 162 or
384 fluid tetrahedra instead of the default 48. The structural grid is not
refined. The larger mixed systems have 1,093 and 2,312 unknowns, respectively;
both exceed the 512-unknown dense-fallback limit and rely on the bounded
iterative solver. No solver tolerances or work limits change with these flags.
On a matched synthetic 1 ms startup, all three grids passed independent
momentum, energy, volume, preload and wall-shear checks. Sampling all fields
on the finest reference nodes gave successive maximum velocity differences of
0.00269 and 0.00173 m/s, while pressure differences were 0.170 and 0.186 Pa.
At 20 ms, the respective sampled velocity differences were 0.0774 and
0.0753 m/s, and the pressure differences were 3.84 and 3.25 Pa. These are
sampled pairwise differences, not exact errors or a spatial-convergence claim.
The [spatial run record](../../validation/tetra-p2-spatial-prototype-v1/run.json)
retains the configurations, source snapshots and audits.

`solid-grid-2`, `solid-grid-3`, and `solid-grid-4` select 48, 162, or 384
structural tetrahedra instead of the default six. The selected solid grid must
divide the fluid grid, so each fluid interface face fits inside one structural
face; incompatible combinations fail before constructing the meshes. This is
not a general crossing-mesh interface. A matched 1 ms joint-refinement run
completed on each of the 2/2, 3/3 and 4/4 fluid/solid grids. Initial interface
force transfer and solid equilibrium, fluid momentum and energy, volume and
wall shear passed independent checks. On the finest reference nodes, successive
maximum solid-displacement differences were 4.56e-8 and 3.06e-8 m; pressure
differences were 0.170 and 0.186 Pa. At 20 ms, the solid-displacement
differences were 4.61e-8 and 3.06e-8 m, while fluid-velocity differences were
0.0774 and 0.0753 m/s. These sampled differences do not establish spatial
convergence. The [joint-refinement record](../../validation/tetra-p2-joint-spatial-v1/run.json)
retains the cases and checks.

In this synthetic fixture the imposed face-local traction ramps from 0.05 to
0.075 Pa over the selected duration. At 20 ms, runs with 20, 40 and 80 steps
passed independent volume, initial equilibrium, per-step momentum and
wall-shear checks. Successive endpoint differences decreased across these
three resolutions for the reported fluid, solid and circuit fields; these
differences are not exact errors. See the [refinement audit](../../validation/tetra-p2-fsi-long-v1/refinement-three-audit.json)
and the [run record](../../validation/tetra-p2-fsi-long-v1/run.json), which
links the individual port audits and source snapshots. A 40 ms attempt with
the default nonlinear limit failed after 20 ms with a nonlinear iteration
limit at both 1 ms and 0.5 ms steps. A 1 ms run with `nonlinear-32` failed
after 20 ms at the linear GMRES iteration limit. The higher limits and longer
allowed duration do not guarantee a completed cycle; using `wide-gmres` with
`nonlinear-32` also exhausted the GMRES iteration limit after 20 ms. These observations do
not establish full-cycle, anatomical or clinical validity.

The sparse tetra solver optionally falls back to pivoted dense LU after an
ILU pivot failure, exhausted GMRES iterations, or 256 iterations without a
10% reduction from the last progress-reference true residual. The caller must explicitly
set `maximum_dense_fallback_dimension`; zero disables it and the hard maximum
is 512 unknowns. The dense path charges a conservative factorization bound
against the same per-solve work budget before allocation and checks the same
true relative residual before accepting its solution. LU is not interruptible
inside the bounded factorization; cancellation is checked before and after it.
P2 and FSI diagnostics count dense solves, with the FSI count covering the
accepted FSI trial rather than other pressure probes. The example's
`dense-fallback` flag enables the 512-unknown limit, and
`nonlinear-64-damped` selects 64 nonlinear solves with a 0.5 relaxation factor
and proportionally larger admitted work. Both require `long`; the latter is
exclusive with `nonlinear-32`. The `nonlinear-64` option instead permits 64
undamped solves, with the same defect tolerances and proportionally larger
work admissions. The three nonlinear-limit options are mutually exclusive.

An independently captured 402-unknown system from the 40 ms synthetic run had
an iterative relative residual of 0.64 at the GMRES limit; an independent
pivoted direct solve reached 9.9e-16. See the
[matrix audit](../../validation/tetra-p2-fsi-dense-v1/matrix-audit-independent.json).
The [Rust replay](../../validation/tetra-p2-fsi-dense-v1/matrix-replay.log)
of that same captured system used the stagnation-triggered fallback after 896
GMRES iterations, charged 204,266,220 work units, and reached the same true
relative residual.
Using the fallback in that run passed the earlier GMRES failure but encountered
a nonlinear iteration limit. A solvable linear system does not establish that
the nonlinear or coupled problem has converged.
At the first pressure trial of the 24th step, 64 solves with 0.5 damping and
the fallback reduced the convection defect from 6.10e-7 N to 1.68e-9 N, still
about 17,000 times its acceptance tolerance; 48 linear solves used the
fallback. The defect was not monotonic. The [trace audit](../../validation/tetra-p2-ffsi-dense-v1/nonlinear-trace-audit.json)
records this single failed trial and does not establish behavior at a finer
time step. The [run record](../../validation/tetra-p2-fsi-dense-v1/run.json)
identifies the exact source snapshots, logs and artifact hashes.

P2 also offers `Mode::Newton` as an explicit alternative to Picard iteration.
It includes both the advected-velocity and advector derivatives in the
convection Jacobian, including the time-stage factor and prescribed mesh
velocity. Newton candidates are accepted only when the full nonlinear
momentum residual on free velocity degrees of freedom meets the configured
absolute-plus-relative limit. The Picard path instead checks its convection-lag
defect. The same nonlinear solve limit and sparse work
admission apply. Each Newton residual evaluation traverses the elements and
is not included in the sparse coefficient-visit count. The factorization and
Newton update may still fail or need damping; no global convergence is implied.
The cardiac example enables the path with `newton` and requests a tighter
linear residual of 1e-13 for the transient model; the steady preload remains
on its original Picard path.

`Mode::NewtonLineSearch`, selected by the example's `newton-search` flag,
also tries up to sixteen damped updates when the current Newton candidate has
not passed. Its first mixed solve supplies an iterate satisfying the new
boundary and discrete continuity constraints to the linear solve's tolerance;
subsequent interpolants preserve those linear constraints to that tolerance.
It uses the free-velocity momentum residual as a descent heuristic;
interpolated line-search states are never returned as accepted solutions.
Final candidates still come from a mixed solve and pass the full momentum
check. If no Newton trial reduces the residual and another solve is available,
one Picard direction is tried from the unchanged iterate. It consumes a
nonlinear solve slot and must pass the same residual check or line search; a
failed Picard search and unrelated errors propagate. The fluid and FSI
diagnostics count these fallback directions and their rejected Newton trials.
Line-search residual evaluations and bounded temporary vectors are
outside the sparse coefficient-visit counter. The accepted FSI trial records
its rejected Newton updates separately from pressure-level backtracks.

In a separate strongly forced synthetic cube fixture, the pre-change Newton
line search fails, while the fallback converges in 53 of 64 permitted solves
with two Picard directions. The regression checks the free-node momentum
residual, weak divergence, cancellation and the solve limit. This case is a
solver stress test rather than a physiological validation. The
[comparison record](../../validation/tetra-p2-picard-fallback-v1/run.json)
retains the paired sources and test outputs.

On the 20 ms synthetic startup with 20 steps, Newton and Picard start from
identical fields. Their maximum endpoint differences are 6.7e-10 m/s for
velocity, 1.1e-7 Pa for fluid pressure, and 8.0e-18 m for solid displacement.
These paired differences are not exact errors. Independent
[momentum and wall-shear reconstruction](../../validation/tetra-p2-fsi-newton-v1/short-20-port-audit.json)
and [combined-volume accounting](../../validation/tetra-p2-fsi-newton-v1/short-20-volume-audit.json)
pass for this run; no full-cycle or spatial accuracy follows from it.

During a coupled pressure line search, an FSI trial that reaches the P2
nonlinear iteration limit or its Newton line-search limit is rejected and the
pressure update is halved.
The pressure Jacobian also retries those specific failures with a probe step
halved at most eight times; it uses the actual representable step in the
difference quotient. The retries consume the same FSI and network budgets.
The rejected attempt counts against the FSI evaluation and admitted-work
limits. Cancellation, resource exhaustion, and other errors propagate. An
accepted trial must still satisfy the existing pressure, volume, structural
and momentum checks. `pressure_nonlinear_backtracks` records this count for
each accepted step; failed runs remain transactional. The example's explicit
`pressure-32` option doubles the per-step pressure-evaluation limit and its
corresponding whole-run, network, sparse and structural work limits. It does
not alter the acceptance tolerances.

The example's optional `retry` flag starts with the requested fixed step and,
after an explicitly recognized recoverable failure, halves the step using the
owned continuation API. It retains the reduced step for later advances, stops
below one sixty-fourth of the requested step or at the run budgets, and records
failed attempts and their reservations. FSI fixed-point nonconvergence is one
of the explicitly retryable numerical failures; cancellation, invalid input
and whole-run budget exhaustion are not. The first step is not retryable. Its
traction profile is evaluated at actual time, so changing the step does not
change the prescribed waveform. This is failure recovery, not a timestep-error
controller; a completed run still needs temporal refinement. The option cannot
be combined with the example's `split` mode.

An isolated divergence-correction experiment triggered FSI nonconvergence at
24.75 ms. The retry charged a conservative reservation and advanced from that
state at half the step; the run later failed at 25.234 ms. The
[retry log audit](../../validation/tetra-p2-divergence-experiment-v1/retry40-retry-audit.json)
records the observed sequence. The divergence-corrected solver remains an
experiment and is not enabled in the working implementation.

The pressure Jacobian probe can shrink its perturbation after a nonlinear
fluid failure; every probe still uses the existing evaluation and work
limits. The optional dense linear fallback can reuse its LU factorization for
up to three residual corrections, each charged to the sparse work budget.
It still returns a solution only when the original true-residual tolerance is
met. A small linear-system test exercises both refinement and budget refusal.

The retry fixture completed a 20 ms synthetic control with no rejected steps;
independent audits reconstructed its volume ledger, port momentum and shear.
In a separate 40 ms run, repeated rejections reduced the step from 1 ms to
0.015625 ms before the dense fallback residual check failed at 26.094 ms. That
run predates the residual-correction change and produced no committed
trajectory. The [retry run record](../../validation/tetra-p2-adaptive-v1/run.json)
records source snapshots, audits and failed-attempt logs. With residual
correction enabled, the 20 ms control again passed the independent audits;
the 40 ms run reached the same 26.094 ms and stopped on the nonlinear Newton
line search at the minimum retry step. A diagnostic replay recorded 20 failed
fluid line searches across pressure trials; in each, all 16 tested step lengths
failed to reduce the free-node momentum residual. The trace's displayed
tolerance is evaluated at the full step, so it does not establish convergence
of the previous iterate. These controls do not establish timestep accuracy
or full-cycle stability. Repeating the 40 ms fixture with the Picard fallback
still stopped at 26.094 ms on the Newton line search; it did not yield a
committed 40 ms trajectory.

The example's `long` progress lines include the actual step duration, maximum
nodal speed, maximum solid displacement and minimum per-step mesh Jacobian
ratio, plus a discrete fluid-energy and port-exchange ledger. The optional
`trace-state` flag requires `long` and emits mesh metadata and full observed
field frames to standard error. Trace output can be large and remains
provisional even when a later step fails. A repeated
40 ms run reported a speed of 1.30 m/s at 24 ms and 20.42 m/s at 26.094 ms,
while its reported per-step Jacobian ratio remained above 0.9997 near failure.
A separate diagnostic replay found that every traced failed direction had a
current momentum residual more than 999 times its own tolerance; several
Newton updates were much larger than the provisional flow. A temporary
mass-regularized direction was accepted in some pressure trials but did not
extend the run. The [diagnostic record](../../validation/tetra-p2-direction-v1/run.json)
preserves these failed runs and the control audit; it does not establish the
cause of the speed growth, temporal convergence or physiological validity.
At 24 ms, the 1, 0.5 and 0.25 ms step sequences report maximum nodal speeds
of 1.30, 0.79 and 0.70 m/s. By 25.5 ms the 0.5 and 0.25 ms sequences report
2.49 and 3.58 m/s, respectively. Both fixed-step runs then fail, at 25.5 and
26.25 ms. These rounded maximum-speed comparisons are provisional observables,
not exact velocity errors or a temporal-convergence demonstration.

The opt-in trace allows an independent reconstruction after a failed run.
For the 40 ms fixture, the reconstruction covers 35 provisional steps after
the first saved frame and matches the discrete convection identity within
8.7e-16 W. At 26.094 ms, the reported convection term is -0.298 W: boundary
kinetic-energy transport contributes about -0.228 W and the relative
velocity divergence term contributes the remaining -0.070 W. Most negative
boundary transport is through the intended inlet; an incoming-flow penalty
on every traction face would therefore change that inlet as well. The
[energy record](../../validation/tetra-p2-energy-v1/run.json) includes the
field trace, quadrature comparison, a completed 20 ms control and analytic
quadratic-traction checks. These numbers describe the implemented discrete
equations on a failed synthetic run, not a continuum energy balance or proof
of the cause of the instability.

`Model::with_kinetic_pressure_faces` optionally adds
`rho * |u_stage|^2 * n / 2` to the prescribed traction on explicitly selected
natural faces. With a base traction of `-p*n`, `p` is a kinetic-corrected
normal-traction potential on those faces, rather than the static pressure
used by the default model. Static and total-pressure boundary conditions are
distinct modeling choices; see [Moshkin and Yambangwai (2009)](https://onlinelibrary.wiley.com/doi/10.1155/2009/372703).
The implemented condition also permits tangential traction, so it should not
be assumed to reproduce every total-pressure boundary formulation. On a
stationary face, its kinetic traction work cancels that face's convective
kinetic-energy transport; on a moving face, mesh-motion terms remain. This
does not establish a complete 0D–3D energy balance.

The selected faces must be unique traction faces, use a nonlinear fluid mode,
and have one pressure convention throughout each circuit port. Selection is
preserved across steady initialization and moving-mesh FSI rebinding. The
example's `kinetic-inlet` flag applies the correction to its inlet and uses
the same model for preload and transient steps. It is an experimental model,
not a validated physiological boundary condition. A matched synthetic run
completed 40 ms with adaptive retries and passed independent momentum, energy,
volume and preload audits. In a source-pinned pre-production prototype of the
same model, 0.5 and 0.25 ms fixed-step runs failed near 36 ms. The
[run record](../../validation/tetra-p2-kinetic-boundary-v1/run.json)
retains the source and checks. With the production implementation and the
undamped 64-solve limit, fixed-step runs stopped at 34, 36 and 36.75 ms for
1, 0.5 and 0.25 ms steps, respectively. The first two stopped in the Newton
line search and the last at the nonlinear iteration limit; no full result
was committed. A matched 20 ms control produced identical fields with the
32- and 64-solve limits. The [refinement record](../../validation/tetra-p2-refinement-v1/run.json)
retains those logs and independent audits of the provisional states.
At the last shared time, 34 ms, successive maximum nodal velocity differences
were 0.73 and 0.45 m/s across those three step sizes; they are differences
between provisional fields, not estimates of exact error. A diagnostic replay
reproduced all 34 recorded 1 ms frames exactly. At its final failed pressure
trial, both Newton and fallback Picard directions failed the 16-step residual
decrease test; their linear solves reported small scaled relative residuals,
which do not alone establish accuracy for an ill-conditioned system. See the
[diagnostic record](../../validation/tetra-p2-newton-diagnostic-v1/run.json).
Additional evaluations that did not change the solver's accepted steps found
a decreasing Newton trial at a fraction of 2^-17; the best sampled Newton
reduction at that failure was about three parts per million. The fallback
Picard direction did not decrease the residual at the sampled fractions down
to 2^-25. These observations do not show that extending the line search would
complete the run.

An isolated experiment combined the kinetic inlet with the consistent fluid
divergence correction `rho * div(u) * u / 2` in the discrete convection term.
The 0.25 and 0.125 ms fixed-step runs completed 40 ms, while the 1 and 0.5 ms
runs stopped at 32 and 33 ms. At 40 ms the two completed runs differed by up
to 2.39 m/s in nodal velocity and 1,232 Pa in nodal pressure; these are not
exact errors and do not establish temporal convergence. For the 0.25 ms run,
independent quadrature measured a maximum net added correction force of
8.13e-5 N. This is the added discrete term, not by itself a physical momentum
imbalance. The [experiment record](../../validation/tetra-p2-skew-kinetic-experiment-v1/run.json)
retains the source, runs and independent checks; the production formulation
is unchanged.

Full-cycle stability, temporal and spatial
convergence, anatomical applicability and clinical validation remain open.

In the 40 ms synthetic fixture, undamped Newton reached 24 ms before a
nonlinear pressure trial failed. Pressure backtracking reduced the residual
but a later Jacobian probe still failed. The Newton line-search variant also
failed after 24 ms at a 1 ms step with both eight and sixteen trial updates.
With a 0.5 ms step it reached 25.5 ms before the fluid line-search error.
These are failed transactional runs, not accepted trajectories or evidence of
full-cycle stability. The successful 20 ms comparison did not exercise
Newton or pressure backtracking. The [Newton run record](../../validation/tetra-p2-fsi-newton-v1/run.json)
retains the source manifests, comparisons and failed-trial traces.

In `replacement-cauchy-traction`, an externally supplied nonuniform port load
ramps from zero to 0.05 Pa during a 1 ms synthetic startup. Independent
quadrature reconstructs the momentum equation at every accepted step on each
moving mesh across 10, 20, 40 and 80 steps; the maximum difference from the
reported nodal residual is 5.6e-19 N. The maximum pressure-matching residual
is 8.2e-12 Pa. The loaded final velocity differs from the matched zero-offset
case, while solid-displacement and solid-velocity successive differences are
not monotonic. These comparisons are not exact errors or a physiological
validation. The [source-pinned run](../../validation/tetra-p2-coupled-traction-v1/run.json),
[startup audit](../../validation/tetra-p2-coupled-traction-v1/startup-audit.json)
and [port-load audit](../../validation/tetra-p2-coupled-traction-v1/port-audit.json)
retain the states, load histories and reconstructions. A full cardiac cycle,
spatial convergence and anatomical or clinical validity remain unestablished.

The `replacement-balanced` fixture includes the initialized 3D fluid in the
original synthetic 0D–1D total instead of adding it to that total. It allocates
approximately 1.001e-9 m³ from the systemic venous compartment after the
deformed 3D mesh has been initialized, while preserving both 3D port pressures.
The chosen total is about 5.162 L; this is a synthetic allocation, not a
patient calibration. Independent reconstruction of the initial and final 0D,
1D and 3D volumes across 10, 20, 40 and 80 steps over 10 ms finds final totals
within 8e-18 m³ of that target, subject to floating-point accounting. The
successive fluid-pressure differences decrease to 0.00262 Pa; they are not
exact errors. A matched 1 ms comparison confirms that this allocation leaves
the initialized 3D mesh and fields unchanged for this fixture, while changing
the donor compartment. The [source-pinned run](../../validation/tetra-p2-volume-balanced-v1/run.json),
[volume and refinement audit](../../validation/tetra-p2-volume-balanced-v1/audit.json),
and [matched comparison](../../validation/tetra-p2-volume-balanced-v1/rebalance-comparison.json)
record the checks and their inputs. The 10 ms interval covers only 1.25% of the
synthetic cycle; the coarse square geometry, unmatched removed resistance and
uncalibrated parameters still preclude anatomical or clinical conclusions.

The partitioned path remains experimental. Coupled circulation waveform and
energy studies, broader temporal and spatial convergence, deforming
anatomical meshes, high-flow reliability and clinical validation remain open.
Earlier duct-series and default-GMRES failures remain unchanged.
