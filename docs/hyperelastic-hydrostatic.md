# Finite-strain hydrostatic initialization

The experimental P2 FSI module initializes a finite-strain dynamic body and
fluid in a constant-pressure, zero-velocity configuration. Separate entry
points support matching, fixed-reference mortar and objective interfaces.
They iteratively transfer the fluid reaction, solve finite-strain static
equilibrium, and update fluid geometry. A constant external solid force is
optional. The returned fluid state must be built on the exact returned mesh;
the model's traction and kinetic-pressure face lists must also match.

Iteration, structural, mesh-motion and interface work are bounded before the
solve. Cancellation and invalid geometry, forces and budgets are rejected.
This is limited to a uniform hydrostatic load and does not initialize general
flow or nonuniform pressure. It does not compute an unloaded patient geometry
or replace a prestressing/inverse-mechanics procedure.

The synthetic test covers matching and both mortar interfaces, invalid input,
cancellation, budget rejection and an initially stationary coupled objective
step. An [independent audit](evidence/hyperelastic-hydrostatic-solid-audit.json)
reassembles finite-strain solid forces and lumped mass for the saved
[objective trace](evidence/hyperelastic-hydrostatic-trace.json). Its maximum
free-force residual is `9.62e-10 N` against a `1e-9 N` bound. Separate tests
confirm that force, mass, material and displacement alterations are rejected.
The audit covers solid equilibrium only; it is not independent fluid or
interface validation, nor mesh refinement, external-solver or clinical
validation.

```sh
cargo test --locked -p hemo-coupling --features p2-fsi --test tetra_p2_hyperelastic_hydrostatic
python3 scripts/test_audit_hyperelastic_hydrostatic.py docs/evidence/hyperelastic-hydrostatic-trace.json
```
