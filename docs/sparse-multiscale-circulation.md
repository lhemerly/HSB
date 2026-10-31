# Experimental compact 3D and closed circulation coupling

`hemo_coupling::sparse_pressure_reservoir::circulation` advances the compact
pressure-node solver with the existing closed 0D/1D circulation on CPU. Each
3D port binds to one vascular compartment; multiple 3D ports may share a
compartment, in which case their source rates are added. Construction checks
port identity, initial pressure, common time and 1D/3D density. The caller
provides the initial fields, geometry, port bindings and SI parameters.

At each lattice step a 3D probe provides outward mass transfers. Their volume
equivalents are applied as constant sources to the circuit during the bounded
1D/0D advance. The 3D solver is rerun from its original step state with the
resulting compartment pressures. Per-port transfers, cap pressures, network
work limits, and collision-adjusted combined 3D/circulation storage are
checked before an atomic commit. Failure or cancellation discards the entire
trial. Split transactions retain the cumulative absolute collision-source
ledger; construction starts a new ledger window. The returned pressure-times-
transfer term is a diagnostic, not full interface energy accounting.

An eight-step synthetic aligned-channel comparison matched the existing
aligned 3D/0D/1D implementation's final populations exactly; per-step transfer,
volumes and network step counts also met the declared test tolerances. A
separate synthetic test carries a cut cube through voxel port mapping into four
coupled 3D/0D/1D steps. Its initial pressure-node populations are explicitly
reimported at the caller's time zero to match the circulation clock. Tests also
cover repeated compartment sources, split replay, mismatched density or clock,
network budgets and cancellation.

The three-port shared-compartment fixture **fails** the configured `1e-8`
relative absolute collision-source limit on its first step in legacy collision
mode. The rejection is retained in the test. A separate uncapped four-step
bookkeeping run accumulated approximately `1.0643e-7` of initial interior
mass; it is not a pass of that limit. A direct source-derivative test checks
that two contributions to one compartment are added.

These are synthetic mechanism and matched-implementation checks, not an
independent accuracy or timestep-refinement study. This explicit one-step
method is not a converged implicit coupling or complete energy model; it has
not been run on the unavailable coronary inputs or hardware GPU and is not a
physiological or clinical model. The pressure-boundary, voxel-resolution and
source-unit limitations remain in force.
