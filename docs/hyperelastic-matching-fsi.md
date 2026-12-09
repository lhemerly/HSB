# Finite-strain matching-interface FSI

`hemo_coupling::tetra_p2_fsi::trial_hyperelastic_step` connects the standalone
neo-Hookean/Miehe dynamic solid to the existing P2 ALE fluid solver through an
explicit `SurfaceMotion` matching interface. It uses the same coupling loop,
work reservations, initial-force and velocity consistency checks, mesh and
interface geometry checks, fixed-point convergence, force transfer, and energy
ledger as the small-strain path. The structural trial remains transactional;
failed coupling does not advance either old state.

The resulting `HyperelasticStep` provides the accepted solid state, endpoint
fluid geometry and model binding, stage and endpoint fields, port histories,
boundary exchange and diagnostics. It supports continued standalone steps.
`trial_hyperelastic_step_diagnostic` can additionally report tentative
fixed-point iterates; callback side effects are not rolled back, and passing a
kinematic check does not guarantee that the later acceptance checks pass.
`trial_hyperelastic_step_inspected` also reports structural trial energy terms
before their acceptance decision, without exposing or committing the candidate.
The experimental [multisecant update](multisecant-fsi.md) is available for the
same coupling loop; the finite-strain fixture tests its backward-Euler path.
An opt-in [fluid warm start](p2-warm-start.md) is available for backward-Euler
Stokes coupling and has bounded synthetic checks.
The caller must provide valid initial loads, select appropriate tolerances, and
account for the nonlinear Newmark energy residual. A separate
[matching-interface circulation link](hyperelastic-circulation.md) supports
bounded runs, continuation, budgeted owned retries and [run checkpoints](hyperelastic-circulation-checkpoint.md).
Separate [fixed-reference mortar runs](hyperelastic-mortar-circulation.md)
handle nonmatching meshes and support run checkpoints. A separate
[objective-transfer circulation run](hyperelastic-objective-run.md) retains
interface history and supports bounded continuation, retries and checkpoints.
Separate [finite-strain objective midpoint runs](hyperelastic-objective-midpoint.md)
support circulation pressure matching, bounded continuation, retries and
checkpoints.

This is an experimental numerical component. A passing bounded synthetic test
does not establish accuracy for arbitrary geometries, timestep refinement,
the upstream pipe problem, or clinical use. The earlier 3D and FSI acceptance
gates remain open.

## Bounded check

The [post-implementation test plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/hyperelastic-matching-fsi-plan.md) records
the scope and acceptance thresholds. Two pressure-driven steps passed for each
of backward Euler and midpoint on a six-tetrahedron solid. An independent
reassembly of the saved fluid reactions and nonlinear solid forces found a
maximum free-equilibrium residual of `8.36e-10 N`, maximum transfer discrepancy
of `1.39e-17 N`, and minimum solid Jacobian of `0.999999634`. The largest
displacement was about `2.0e-7 m`: this fixture exercises the finite-strain
implementation at very small strain. The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/hyperelastic-matching-fsi-audit.json)
and [compressed trace](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/hyperelastic-matching-fsi-trace.json.gz) are
available for inspection; mutation checks rejected corrupted histories and forces.

This trace was selected after the functional test and is not blinded. No
cross-solver comparison, spatial or temporal refinement, or upstream pipe FSI
run is implied by these checks. In particular, they do not resolve the earlier
pressure-refinement and pressure-sensitivity acceptance failures.
