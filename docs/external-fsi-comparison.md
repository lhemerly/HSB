# Comparison with external FSI suites

## Additional cardiac-suite reference: Ambit

On 2026-10-31 we inspected [Ambit at commit
`40dd344953ef2d546bd9b52f142f9f2de70dd47b`](https://github.com/marchirschvogel/ambit/tree/40dd344953ef2d546bd9b52f142f9f2de70dd47b).
Ambit documents monolithic ALE FSI and monolithic coupling to 0D circulation;
Heart's present FSI uses partitioned fixed-point iterations. This distinction
is a reason to investigate solver architecture, not evidence that either
approach is automatically correct or that a monolithic implementation alone
will fix Heart's observed convergence or pressure-refinement failures.

The pinned [arterial FSI–0D test](https://github.com/marchirschvogel/ambit/blob/40dd344953ef2d546bd9b52f142f9f2de70dd47b/tests/test_fsi_flow0d_p1p1_artseg_fluidgov_neumann_neumann.py)
is a concrete comparison candidate: it uses a tetrahedral arterial segment,
finite-strain solid, ALE fluid, a resistive 0D load, five executed time steps,
and published point checks for displacement, velocity and pressure. Its
stabilized equal-order P1/P1 fluid differs from Heart's P2/P1 fluid; its
Sussman–Bathe volumetric energy differs from Heart's Miehe material. Its ALE
boundary conditions, units, geometry, load and time integration must also be
matched or their effects separated before interpreting differences. The
published point values are regression checks, not continuum-accuracy or
clinical validation.

Ambit's separate [3D solid–0D chamber test](https://github.com/marchirschvogel/ambit/blob/40dd344953ef2d546bd9b52f142f9f2de70dd47b/tests/test_solid_flow0d_monodir_4elwindkesselLsZ_chamber.py)
uses a volume-coupled hollow chamber and checks 0D outputs, providing a
smaller next comparison once material and circuit equations are matched. Its
[four-chamber 0D test](https://github.com/marchirschvogel/ambit/blob/40dd344953ef2d546bd9b52f142f9f2de70dd47b/tests/test_flow0d_0dheart_syspul.py)
also specifies activation, valve laws, time stepping and a periodicity check;
Heart's current closed-circulation service does not promise periodic
convergence. These tests have not been run or reproduced in Heart. This host
does not currently expose Docker, MPI, dolfinx or petsc4py on the checked
paths; obtaining a runnable reference remains open.

Priorities are to finish the in-progress independently audited pipe sequence,
establish an apples-to-apples external case with documented units and matching
initial/boundary conditions, then compare fields and conservation under mesh
and time refinement. In parallel, evaluate a small monolithic coupled
prototype against the existing partitioned method on the *same* case and
acceptance gates. A synthetic activated cycle is useful for integration
coverage, but does not replace either external comparison or cycle-to-cycle
convergence checks.

This is a feasibility review, not a cross-solver validation or a completed
simulation. On 2026-10-31 we inspected
[svMultiPhysics](https://github.com/SimVascular/svMultiPhysics/tree/100b5ac4ea54e501e7750efb669339c63963fc14)
at commit `100b5ac4ea54e501e7750efb669339c63963fc14` and the
[preCICE FSI3 tutorial](https://precice.org/tutorials-turek-hron-fsi3.html).

svMultiPhysics documents a monolithic ALE fluid–structure solve, a separate
mesh-motion equation and an svZeroDSolver interface. Heart's current
`tetra_p2_fsi` implementation instead uses partitioned fixed-point coupling.
It supports small-strain dynamics and a newer [finite-strain
matching-interface path](hyperelastic-matching-fsi.md), including a
[circulation link with bounded runs and owned retries](hyperelastic-circulation.md).
Finite-strain matching and fixed-reference mortar circulation runs support
checkpoints; [objective-interface runs](hyperelastic-objective-run.md) retain
history and support bounded continuation, retries and checkpoints.
Separate [finite-strain midpoint runs](hyperelastic-objective-midpoint.md)
support circulation pressure matching, bounded continuation, retries and
checkpoints.
Those differences are design choices to evaluate, not proof that either
implementation solves the other's problem.
svMultiPhysics also has a
[test guide](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/tests/README.md)
that recommends independent references, refinement and testing sensitivity to
input changes.

The upstream [pipe case](https://github.com/SimVascular/svMultiPhysics/tree/100b5ac4ea54e501e7750efb669339c63963fc14/tests/cases/fsi/pipe_3d)
and [pipe/RCR case](https://github.com/SimVascular/svMultiPhysics/tree/100b5ac4ea54e501e7750efb669339c63963fc14/tests/cases/fsi/pipe_RCR_3d)
are promising cardiovascular comparisons. Their checked-in solver inputs use
five steps of `1e-4` in the case's time units, a neo-Hookean solid and pressure, velocity and
displacement output. The upstream [test](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/tests/test_fsi.py)
checks those fields against a reference. Five steps are useful for a bounded
regression, not evidence of a complete cardiac cycle.

We retrieved the published pipe reference `result_005.vtu` from Git LFS and
verified its 227,356 bytes against the upstream LFS SHA-256
`b13d09a343a3fd8d033b0e3ecaf2cd94ce68e2ee8665144f7a53cca201db4266`.
An existing project VTU decoder reads 2,541 points, 1,920 cells, two domain
IDs and the named pressure, velocity and displacement arrays. All decoded
cells are VTK type 12 (hexahedra); Heart's current VTU volume admission accepts
linear tetrahedra. We also retrieved and checked the exact LFS hashes and sizes
of both volume meshes and all seven named boundary faces, as recorded in the
[artifact receipt](evidence/svmultiphysics-pipe-reference.json). The fluid
mesh has 1,869 points and 1,600 hexahedra; the solid mesh has 672 points and
320 hexahedra. A [domain-aware reference node map](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svmultiphysics-reference-node-map.md)
preserves the separate coincident interface points for future comparisons.
The files do not establish their units merely through their
numeric ranges. A [CGS unit hypothesis](svmultiphysics-pipe-units.md) is
consistent with examples in related SimVascular documentation, but is not
proven for this pipe test. The upstream solid's nonlinear material also differs from
Heart's small-strain model; the newer finite-strain law passes a [selected
pointwise source-equation comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svmultiphysics-material-parity.md).
Directly comparing the fields would still
confound geometry, constitutive response, units and time discretization.

The reference was inspected, but no svMultiPhysics or preCICE run was made.
On this machine `svmultiphysics`, `svMultiPhysics`, `precice-config`,
`mpiexec`, Docker and Podman were not found on PATH. Upstream test meshes and
reference outputs use Git LFS. The next useful comparison must establish units
and pressure gauge, choose compatible material and initial/boundary conditions,
and compare matched observables over the same times and spatial locations.
A [tetrahedral preparation](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svmultiphysics-pipe-conversion.md) now preserves
the upstream boundary tags and passes native interface admission. Compatible
solid and fluid discretization, matched boundary conditions and an external run remain open; do not silently treat
the upstream reference as a tetrahedral Heart solution.

## What still differs in the pipe case

The following compares the pinned [upstream input](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/tests/cases/fsi/pipe_3d/solver.xml)
with Heart's current probe. Matching input numbers alone does not make the
solutions equivalent.

| Aspect | Pinned svMultiPhysics case | Current Heart probe |
| --- | --- | --- |
| Fluid and coupling | Coupled FSI equation with a backflow-stabilization coefficient of `0.2`. | Partitioned FSI; the original and strict pipe sequences use backward-Euler Stokes flow. Separate nonlinear and nonlinear-with-backflow experiments were interrupted after one solver-accepted step each; both passed solid, flux and momentum but failed independent continuity checks. |
| Mesh motion | Separate coupled mesh equation with Poisson ratio `0.3`. | Harmonic extension of interface motion. |
| Time control | Five `1e-4` steps, with spectral radius `0.50` specified in the input. | Backward Euler for the fluid and Newmark dynamics for the solid; the bounded sequence also uses five `1e-4` steps. |
| Domains | Original hexahedral fluid and solid meshes. | Converted tetrahedral domains with a quadratic fluid velocity field. |
| Units | Not declared by this case. | Numerical scale `1` for length, mass and time; this is not evidence of the upstream physical units. |

Before using the published output as an accuracy gate, match or independently
account for the fluid equations, mesh-motion law, time integration, boundary
conditions and units, then establish spatial and temporal convergence. A
diagnostic field difference from the current probe would combine these
effects and cannot identify which implementation is more accurate.

[preCICE's acceleration guidance](https://precice.org/configuration-acceleration)
describes IQN-ILS (Anderson-type acceleration) with filtering of nearly
dependent history columns. It also discusses scaling multiple coupling fields,
reusing history across time windows and solving the participants sufficiently
accurately. Heart now has an optional [filtered-history experiment](filtered-multisecant.md),
but its relative-column filter, bounded history and displacement-only data
differ from a configured preCICE IQN-ILS run. The original variant resets
history each step; an opt-in [sequence variant](filtered-history-reuse.md)
retains accepted-step differences. Heart's
fluid algebraic residual and interface displacement tolerance measure
different quantities, so their numeric tolerances cannot be compared directly.
Neither the guidance nor the synthetic Heart tests establishes which change
will make this pipe case converge.

preCICE's FSI3 is a complementary, established added-mass benchmark using
separate fluid and solid participants. Its documented configuration can take
hours and does not by itself provide a cardiovascular or clinical validation.
No upstream suite's availability removes the need to establish the interface,
licensing, model equivalence and accuracy of a Heart integration.

A subsequent [Heart pipe trial](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svmultiphysics-pipe-fsi-warm-80-plan.md#observed-result)
accepted one coupled step and passed the independent solid and interface
audit. A later [strict-coupling step](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svmultiphysics-pipe-strict-plan.md#observed-first-step)
passed solid, interface, flux and momentum checks but failed the independent
row-wise continuity check. These are not svMultiPhysics or preCICE executions,
matched-field comparisons, or evidence that the source units and model
formulations match.

## Next comparison to test

An opt-in, bounded [cross-step history experiment](filtered-history-reuse.md)
inspired by preCICE's IQN-ILS configuration now passes a shifted fixed-point
check with a known solution and a bounded coupled fixture. It is scoped to a
single matching-interface sequence, so history cannot be supplied across a
changed interface. A [comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/filtered-history-pipe-plan.md#observed-start) with the current-step
filtered method ran on the same continuity-gated pipe configuration and was interrupted after one solver-accepted step per arm,
with identical initial states, fluid tolerances, coupling limits and work budgets. Record coupling
iterations, participant work and all independent checks for every accepted
step; preserve any failures. A smaller iteration count alone would not establish
that the solution is accurate or that the implementation matches preCICE.

In parallel, establish the upstream pipe's units, pressure gauge, constitutive
parameters and boundary conditions, and account for the hexahedral versus
tetrahedral meshes, fluid model, mesh motion and time integrators. Only then
can a matched field comparison or refinement study support a cross-solver
claim. The reference output already retrieved is useful for preparation, not a
substitute for matching those assumptions.
