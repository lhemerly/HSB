# Elastic cavity/circulation exchange refinement: fixed plan

The earlier synthetic circulation experiment varied the internal 0D/1D step
but did not refine the cavity/network exchange. Test the actual coupled path
using the same 16-cell vessel, two compartments and quasi-static cavity; do
not replace the simulation with an analytical or lumped-vessel proxy. Use a
0.08 s horizon, fixed 0.00025 s maximum internal network step, and exchange
steps 0.01, 0.005, 0.0025 and 0.00125 s. Initialize the cavity to 0.1 Pa and
compartments to 0.069 and 0.531 Pa. Use bracket [0, 0.5] Pa, pressure bracket
tolerance 1e-9 Pa, and per-step cavity volume tolerance 1e-12 m³. No
calibration or patient interpretation is implied.

Save the complete initial and end-of-exchange states, network work counts,
source and combined-volume ledgers. Record cavity and both compartment
pressures and the center vessel cell flow at common times 0.02, 0.04, 0.06
and 0.08 s. Independently reconstruct cavity and network volumes, 0D pressures,
cavity resistor transfer, physical clocks and combined volume at each step.
Require absolute reconstructed volume errors below 1e-12 m³ and nonzero vessel
cell flow exceeding 1e-12 m³/s. Record all failing steps and return nonzero on
failure; do not hide rejected runs or tune thresholds after observation.

For each adjacent pair, take the maximum phase difference across all three
pressures divided by 0.5 Pa, and separately across vessel cell flow divided by
1e-7 m³/s. Require all differences below 0.05 and the final adjacent difference
less than 0.8 times the first for both quantities. Report every pair and their
ratios; no assumed order or independent accuracy is claimed. The fixed inner
step may create a numerical floor; this is one finite-window comparison and
says nothing about anatomical validity, spatial convergence, or 3D FSI. Preserve
the original trajectory and audit unchanged. Log actual runtime and maximum
process RSS, noting that they include Cargo; establish CPU source/toolchain and
commands. Confirm relevant previous tests and frozen replay still pass.
