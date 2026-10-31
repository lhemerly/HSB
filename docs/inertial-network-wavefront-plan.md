# Inertial network comparison across a vessel wave transit

Extend the previously fixed inertial-wall, 0D and 1D synthetic case to 0.060 s,
longer than the approximately 0.046 s one-way vessel wave-travel time. Keep
the same geometry, initial state, material, resistances, chamber compliance,
pressure and interface limits. Sample 0.015, 0.030, 0.045 and 0.060 s so the
midpoint wave and the first opposite-end arrival are included. The 0.045 s
phase is close to the first arrival; do not hide instability or nonconvergence
there.

Before comparing production, independently extend the previously coded
linearized staggered reference to these four phases. Use 256, 512, 1024 and
2048 reference cells plus a 2048-cell half-timestep control, retaining the
endpoint-resistance stability bound. Require each final spatial difference in
pressure, both port flows, midpoint flow and wall displacement <=0.002 and no
greater than its preceding spatial difference, using 0.5 Pa, `1e-7 m³/s` and
`1e-6 m` scales. Require each half-timestep difference <=1e-5 and fluid-storage
drift <=1e-12 m³. If the reference does not qualify, preserve the failure and
do not present the production comparison as qualified.

Run the actual coupled CPU path with 16, 32, 64 and 128 vessel cells, 24 outer
steps over 0.060 s and 0.000125 s maximum network substep. At all four phases
compare three pressures, both signed 1D port flows, the two-center average
midpoint flow, and wall displacement to the qualified reference. Require each
grid's maximum normalized error for each quantity <=0.05, strictly decreasing
maximum port-flow error across the four grids, and 64-to-128 phase differences
in port and midpoint flow <=0.01 and no greater than 32-to-64 differences.
Check the established per-step pressure, inventory and interface-energy limits,
positive state and nonzero 1D flow. Retain failed gates without changing
thresholds. Compare the midpoint flow before and after wave arrival to confirm
the test actually exercises that transition. Independently reconstruct the
saved solid update, volumes, port laws and interface ledger; the audit does not
independently integrate the nonlinear vessel stages or stage-source work.
Pin the earlier short-horizon evidence, source and executable hashes, complete
histories, reference, failures and process resources. Use <=120 s and 2 GiB RSS
per process, <=256 MiB retained output and >=2 GiB free disk. This remains a
linearized-reference comparison on a synthetic case, not full nonlinear,
anatomical, 3D fluid or clinical validation.
