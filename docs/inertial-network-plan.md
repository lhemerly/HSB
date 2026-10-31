# Inertial cavity coupled to a closed 0D/1D circulation

Connect the dynamic tetrahedral wall and its linearized, uniform-compliance
fluid chamber to a selected vascular compartment of an existing closed
`Circulation` through a positive resistance. Positive transfer is from the
circulation into the cavity. For a candidate end pressure, solve the wall from
the unchanged committed state, calculate fluid transfer as `S·Δu + Cc Δp`,
and advance a clone of the real 0D/1D network with the corresponding constant
negative compartment source over the exchange interval. Enforce
`R Q = (pcomp0 + pcomp1 - pc0 - pc1)/2` with a bounded secant search. The
network's own Heun stages determine vessel/compartment exchanges and integrate
the source-pressure work. Use its vessel-energy diagnostic, but do not claim a
complete exact energy ledger for the 1D network.

Check pressure residual, chamber-plus-network volume inventory, source-volume
consistency, solid acceptance, and the interface-energy residual
`ΔEsolid + ΔEchamber + network_source_work + R Q² dt` against explicit caller
tolerances. The last term uses endpoint trapezoidal pressures, while source
work uses actual accepted network stages; the residual measures their mismatch
as well as solver error. Bound all solid evaluations and the aggregate accepted
network steps/attempts across pressure candidates. On network failure, report
completed prior work; the existing network API cannot return the work consumed
inside its failed advance. Rejected, cancelled, discarded or unconverged trials
must not modify either committed component. Check clocks, model identity,
binding, pressure bounds and positive chamber/compartment volumes.

Before running the fixed synthetic check, use a 16-cell vessel, two existing
vascular compartments, a one-tetrahedron wall with one free x degree, chamber
compliance `1e-6 m³/Pa`, coupling resistance `5e6 Pa s/m³`, initial chamber
pressure `0.1 Pa`, compartment pressures `0.069, 0.531 Pa`, and a 0.012 s horizon.
Run 6, 12 and 24 outer steps, with 1D/0D maximum substep `0.000125 s`; compare
the same-solver terminal states using the finest trajectory and require each
coarser-to-finer normalized terminal cavity-pressure and wall-displacement
difference <=0.05 using fixed scales 0.5 Pa and 1e-6 m. Require pressure
residual <=1e-8 Pa, total and per-source volume residual <=1e-12 m³, and
interface energy residual <=1e-9 J at every step. Check reverse pressure flow,
reversed vessel orientation, an equilibrium control, split replay, discarded
trial, model/clock/binding failures, secant exhaustion, network and solid work
limits and cancellation. Independently reconstruct wall displacement and
pressure work, compartment pressure, actual transfer, network/cavity volume
ledger and the interface-energy arithmetic from saved states and stage reports;
do not claim the audit independently re-solves all vessel updates. Retain
source hashes and failed cases. Use 120 s, 2 GiB RSS and 256 MiB retained
output per process and >=2 GiB free space. This is a synthetic lumped-fluid
and 1D-vessel research path, not resolved moving-mesh flow or clinical use.

The first test attempted compartment pressures `[100, 80] Pa`, but fixture
construction rejected them as outside the vessel's subcritical interval before
any coupled trajectory ran. Use the existing fixture's admitted pressures
`[0.069, 0.531] Pa`, initial cavity pressure `0.1 Pa`, and comparison scales
`0.5 Pa` and `1e-6 m`. Keep the same step sizes and numerical tolerances. The
failed test output is retained as a preflight result; no benchmark result was
available when these admissible input scales were selected.
