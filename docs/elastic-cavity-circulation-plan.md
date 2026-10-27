# Elastic cavity with 0D/1D circulation: fixed plan

Couple the existing synthetic quasi-static elastic cavity to one vascular
compartment of an existing closed 0D/1D `Circulation` through the cavity's
resistor. For each bounded candidate cavity pressure, solve the actual static
wall, calculate its volume change, clone the committed circulation and advance
its existing coupled 0D/1D stages with a constant compensating volume source.
The candidate's end compartment pressure supplies the resistor boundary. Use
an explicit caller-declared pressure bracket; evaluate both endpoints, require
a sign change and bisect to the declared pressure and volume tolerances. Do
not infer global monotonicity or accept an unbracketed result. Reuse the last
fully evaluated circulation candidate, count all successful network steps and
attempts across the pressure search against a shared budget, and return no
partial state on error, cancellation or budget exhaustion.

The cavity and circulation must start on the same physical clock. Their
candidate endpoints, source-integrated volume, the cavity resistor transfer
and the combined 0D+1D+cavity volume must agree within `1e-12 m³`. Preserve
the existing actual incremental cavity mesh, kinematic projection, scalar and
wall-work checks. A single commit advances the cavity and circulation together;
staged states cannot advance. The resistor's source-pressure work is an
interface quantity, not a complete 0D/1D network energy ledger. No coupled
energy-conservation claim is made here.

Before running results, use a synthetic 16-cell, 0.01 m vessel and two
vascular compartments, with the same parameter scales as the existing
pressure-channel circulation fixture: 0.3 Pa tube reference pressure,
100 Pa tube stiffness, compartment compliances `3.5e-7` and `7.5e-7 m³/Pa`,
connection resistance `5e6 Pa·s/m³`, port resistance `1e6 Pa·s/m³`, fluid
density `1060 kg/m³` and viscosity `0.004 Pa·s`. Initialize compartment
pressures at 0.069 and 0.531 Pa and the elastic cavity at 0.1 Pa; couple the
cavity to compartment 1 with resistance `5e6 Pa·s/m³`. Use six exchange steps
of 0.002 s, pressure bracket `[0,0.5] Pa`, and compare maximum 1D/0D substeps
0.0005, 0.00025 and 0.000125 s. The finest run is a same-solver sensitivity
reference, not independent accuracy evidence. Require four-phase normalized
differences in cavity and compartment pressures below 0.05 of a 0.5 Pa scale;
record the actual trend and do not claim order from these three runs. Require
nonzero 1D cell-flow changes and distinguish them from prescribed face fluxes.

Independently reconstruct source and combined-volume balances, resistor law,
clock progression, binding pressure and pressure-bracket consistency from
complete trajectories and saved 1D cell states. Check reverse flow and reversed
vessel orientation, equilibrium, cancellation, pressure-bracket rejection,
aggregate network-work exhaustion, staged-state rejection, discard and split
replay. Re-run the frozen fixed-pressure and closed-reservoir trajectories
after refactoring, as exact comparisons. Validate Rust 1.88 and the installed
default, strict Clippy, and relevant 0D/1D, geometry, fields, mechanics and
coupling tests. Preserve errors and failures rather than changing the plan.

This synthetic route is a 0D/1D fluid and quasi-static wall coupled by a
resistor, not a 3D momentum or dynamic FSI solver. Independent anatomical
validation, temporal convergence of the outer exchange, 1D spatial refinement,
full energy accounting and physiological/clinical acceptance remain open.
