# Converted pipe P2 fluid probe plan

This is a fixed-wall, one-step Stokes probe on the tetrahedralized upstream
fluid geometry, not a coupled FSI simulation or cross-solver comparison. A
unit numerical scaling is used for length, mass and time; it does not establish
the upstream physical units. Use the source input numbers for density `1`,
viscosity `0.04`, inlet pressure `50000`, outlet pressure `0`, and timestep
`1e-4`, with symmetric-gradient viscous traction. Set both inlet and outlet to
natural traction and keep the remaining fluid boundary stationary. This differs
from upstream in wall motion, convection, time scheme, discretization and
possibly backflow stabilization, so agreement is not an acceptance goal.

Before attempting the step, independently count the exact P2/P1 element
pattern and admit the mesh with a 65,536 velocity-node and 18,000,000 sparse
nonzero budget. The old defaults remain unchanged. On a completed step, retain
the full P2 velocity and P1 pressure, verify all fields are finite, reconstruct
the port fluxes from the edge nodes, verify the reported fluxes and boundary
constraints, require nonzero flow, and check net flux within `1e-7` plus
`1e-6` times the sum of port flux magnitudes. Record any failure honestly.
No flow accuracy, timestep convergence, material equivalence or clinical
acceptance is implied by a completed solve.
