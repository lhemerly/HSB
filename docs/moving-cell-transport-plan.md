# Cellwise moving-volume and passive transport: fixed plan

Bind a geometric motion trial to its exact reference mesh. Combine it with the
existing tetrahedral flux topology to construct one signed swept volume per
unique face, positive outward from the owner and into the neighbour. Recompute
the face motion from the reference and endpoint coordinates; check it against
the original boundary ledger. For every cell, require that its signed sum of
swept face volumes matches its endpoint volume change within explicitly
declared absolute and relative tolerances. Check source mesh identity, work
limits, finite values and cancellation. Internal faces have one shared value,
so they cancel by construction in the global ledger.

Add a pure, bounded, first-order finite-volume passive-scalar step on that
moving mesh. The caller supplies integrated *physical* volume flux for each
unique face (owner-outward sign), old cell concentrations and boundary inflow
concentrations. Require each cell's physical integrated flux to balance within
a declared tolerance; the component does not infer incompressibility or solve
momentum. The relative transport volume is `physical - mesh_swept`. Apply one
upwind scalar exchange per face, with exactly opposite signs for adjacent cells;
reject missing inflow values, invalid concentrations, negative updated mass and
an outgoing-volume CFL above one. Return new concentrations and a global mass
balance ledger without mutating the input. A geometric flux is not a physical
fluid flux. The caller remains responsible for time synchronization, field and
unit provenance, pressure and physiological validity.

Before execution, check:

* Six-tetrahedron cube expansion, translation and nonuniform displacement:
  every cell GCL residual at most `1e-12 m³`, shared internal face sign and
  independent boundary identity. An independent per-cell, per-face calculation
  must agree to `1e-12 m³` using a different time quadrature.
* A constant scalar under nonuniform moving geometry with zero physical flux
  and matching boundary inflow remains constant to `1e-12`, and the global mass
  change equals the separately summed boundary scalar exchange. This includes
  moving ports rather than imposing zero net mesh flux.
* On a fixed two-cell mesh, prescribed divergence-free through-flow with
  unequal cell values reproduces independently computed upwind masses and
  preserves the exactly opposite shared-face exchange.
* Reject mismatched source mesh, malformed or divergent physical fluxes, missing
  inflow data, negative/nonfinite scalars, CFL violation, insufficient work and
  cancellation without modifying input. Test zero and reversed flow.
* Run focused geometry/fields and coupled-feature tests and strict Clippy on
  Rust 1.88 and the installed default, plus formatting and an independently
  calculated multi-cell GCL audit.

The prescribed scalar step is not an incompressible momentum solver, an FSI
solver, tissue transport, anatomical validation or a clinical model. It
assumes time-integrated fluxes and piecewise-constant upwind scalar values;
it does not certify temporal accuracy or boundary measurement provenance.
