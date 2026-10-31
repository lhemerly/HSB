# Objective-interface FSI initialization

`tetra_p2_hydrostatic::initialize_objective` finds a static solid and a
constant-pressure, zero-flow fluid state. `tetra_p2_steady_fsi::initialize_objective`
finds a static solid and stationary Stokes or Navier–Stokes fluid state for
supplied port pressures, body forces and optional face-local traction offsets.
Both use the objective displacement map on the reference interface and the
transpose of its tangent at the candidate solid configuration for P2 fluid
reactions. Interface nodes own their full residual, including contributions
from adjacent constrained walls. Non-interface exterior vertices remain fixed.

The initializer returns an owned fluid mesh and solid state. Rebuild the P2
model on that mesh and obtain its fluid state from the returned equilibrium.
To start `trial_objective` or `run_objective`, pass `previous: None`, the
returned state and the actual initial pressure and force histories. A coupled
circulation trial additionally requires the supplied face pressures to match
its initial circuit pressures. The stationary fluid/solid solve does not put
that circuit into steady state.

`objective_mortar_work_bound` reserves five underlying mortar work limits per
fixed-point iteration: objective displacement, geometry admission, P2 reaction
condensation, reconstruction of the current objective state, and force
transfer. It counts conservative face/sample visits rather than measured work;
model construction, allocations and vector operations are outside that bound.
Existing harmonic, solid, sparse and geometry limits still apply. Calls are
transactional and cancellation leaves inputs unchanged.

The synthetic curved, nonmatching 1 mm fixture exercises hydrostatic and
stationary Stokes initialization, a stationary Navier–Stokes initialization
and nonlinear startup, plus two Stokes circulation steps and an objective
checkpoint round trip. An independent reconstruction checks the Stokes
momentum residual, objective map and transpose, condensation and static force
imbalance. It does not independently reconstruct the nonlinear or hydrostatic
solutions. See the [validation record](../../validation/objective-initialization-v1/run.json).
The objective frame remains nonlocal, and these checks do not establish
anatomical accuracy, complete-cycle behavior or clinical validity.
