# Independent linearized reference for the inertial 0D/1D coupling

Before evaluating the new cases, compare the existing nonlinear vessel and
inertial-cavity path with a separately coded continuous linearization around
the vessel's 0.3 Pa reference state. Preserve the earlier aligned synthetic
geometry and parameters: 0.01 m vessel, area `9e-6 m²`, stiffness 100 Pa,
density 1060 kg/m³, viscosity 0.004 Pa s, two reservoir compliances `3.5e-7`
and `7.5e-7 m³/Pa`, port resistances `1e6 Pa s/m³`, compartment and cavity
resistances `5e6 Pa s/m³`, fluid chamber compliance `1e-6 m³/Pa`, and the
one-free-degree tetrahedral inertial wall. Initial compartment pressures are
0.069 and 0.531 Pa, chamber pressure 0.1 Pa and vessel pressure 0.3 Pa; wall
displacement, velocity and vessel flow start at zero.

The independent reference discretizes linearized vessel pressure at cell
centers and flow at internal faces. The endpoint resistor relations drive
two lumped compartment ODEs; chamber pressure obeys `Cc dp/dt = Q - g v`,
with solid `m dv/dt = g p - k u` and `du/dt = v`. Integrate this ODE system
with separately coded RK4, using a CFL-based timestep. Qualify the reference
before comparing production: run 256, 512, 1024 and 2048 reference cells,
plus a 2048-cell half-timestep control, at physical phases 0.003, 0.006,
0.009 and 0.012 s. Require the last spatial pressure, two port-flow and wall
displacement differences, normalized by 0.5 Pa, `1e-7 m³/s` and `1e-6 m`,
to be <=0.002 and no larger than the preceding spatial differences. Require
the finest half-step differences <=1e-5 on the same scales, and reference
fluid-storage drift <=1e-12 m³. If the reference fails, retain the result and
do not claim the production comparison is qualified.

Run the actual coupled CPU path for 24 outer steps over 0.012 s using 16, 32,
64 and 128 vessel cells and maximum network substep 0.000125 s. At the four
specified phases, compare chamber and both compartment pressures, both signed
1D port flows and the wall displacement against the qualified reference.
Require each grid's maximum normalized pressure, port-flow and displacement
errors <=0.05, and strictly decreasing maximum port-flow error over the four
grids. Require the maximum 64-to-128 port-flow difference <=0.01 and no greater
than the 32-to-64 difference. Require the original per-step pressure, fluid
inventory and interface-energy limits, positive areas and volumes, and actual
nonzero 1D cell flow. A failed gate remains failed; no fitting, retuning or
clinical inference is permitted. Preserve complete histories, reference and
production results, numerical failure data, binary and selected source hashes,
and independent ledger/metric reconstruction. The reference is linearized,
and comparing this observed synthetic case does not prove nonlinear general
accuracy. Run each process within 120 s, 2 GiB RSS, 256 MiB retained output,
and >=2 GiB disk headroom.

The first reference preflight overflowed before producing a valid result. Its
wave-only timestep omitted the faster endpoint-resistance relaxation, whose
linear rate is `1/(Rp*Cl*dx)`. Before any production comparison, revise the
reference step bound to `0.5*min(dx/c, Rp*Cl*dx)` and halve it for the declared
time check. Preserve the failed preflight and its logs; the original scientific
gates remain unchanged.

The first complete comparison campaign finished all runs but its arithmetic
audit rejected an endpoint because it imposed a `1e-15 m³/s` port-law residual.
The existing characteristic solver's documented criterion is `1e-6 Pa`,
equivalent to `1e-12 m³/s` at the fixed `1e6 Pa s/m³` port resistance. The
corrected audit checks that actual pressure criterion; the failed audit and
all scientific accuracy and refinement gates remain unchanged.
