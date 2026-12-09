# Moving-cell geometric flux and passive scalar

`hemo_fields::moving_flux` connects a prescribed [motion trial](moving-volume-accounting.md)
to the existing tetrahedral face topology. The trial now borrows its exact
reference mesh, and the ledger rejects a different mesh instance. It computes
one swept volume per unique face, positive out of the owner and into the
neighbour. It checks every cell's signed face sum against that cell's volume
change and checks boundary values against the original motion ledger. Internal
faces use the same value with opposite signs. Face and cell counts, cancellation
and explicit absolute and relative tolerances bound the operation.

The module also provides a pure, first-order upwind step for a nonnegative
passive scalar. The caller supplies **integrated physical volume fluxes in m³
per step**, in topology face order and owner-outward orientation, plus cell
concentrations and boundary inflow values. Physical fluxes must balance in each
cell within the declared tolerance. The transport volume is physical flux minus
mesh-swept volume; the step rejects missing inflow values, negative or
nonfinite data, an outgoing-volume CFL above one, and failed conservation.
It reports relative face volumes, scalar face transfers, maximum physical
imbalance and its tolerance, maximum CFL and the global amount ledger.
Concentration units are chosen by the caller; amounts use those units times m³.

One net relative-flux sign is used per face for the whole step. **The caller
must subdivide a step containing a relative-flow sign reversal**; an integrated
net flux cannot reveal such a reversal. The method does not infer field time
synchronization, source units, boundary measurements or pressure. It is
first-order and can be diffusive; no general temporal or spatial accuracy is
claimed. The relative-velocity form is consistent with the ALE formulation
described in [Sandia's technical documentation](https://www.sandia.gov/files/sierra/Aria_Users_5_26/theory/ale.html).

An opt-in [constant-physical-flux guard](moving-flux-reversal.md) detects computed intra-step relative-flux reversals before using one upwind direction. It does not infer time-varying physical flux.

A separate [sign-resolved transport path](moving-flux-gross-transport.md) integrates both directions under constant physical face flux and uses a gross outgoing CFL check.

The [fixed checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/moving-cell-transport-plan.md) pass for expansion,
translation and nonuniform motion on a six-tetrahedron cube. Every cell's
swept-volume sum matches its volume change, and a constant scalar remains
constant under zero physical flux with matching boundary values. A separate
two-cell test matches analytical upwind amounts for forward and reversed
through-flow. Mismatched mesh identity, altered boundary ledger, divergent
physical flux, missing inflow, invalid scalar values, excessive CFL, work
limits and cancellation are rejected.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/moving-cell-flux-audit.json) reconstructs cell
incidence and outward orientation and uses four-point Gaussian integration for
all 18 faces, including six shared faces. It checks the per-cell volumes and
uniform-scalar ledger against the fixture; the maximum discrepancy across its
reported quantities was `1.78e-15`, below `1e-12`. The
[check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/moving-cell-transport-checks.json) contains the
two-toolchain results and source hashes.

This is a synthetic moving-grid transport component, not a velocity or
momentum solver, dynamic fluid–structure coupling, tissue transport,
anatomical validation or clinical prediction. The motion trial's floating-point
Jacobian checks and lack of global nonadjacent-intersection certification
remain in effect.
