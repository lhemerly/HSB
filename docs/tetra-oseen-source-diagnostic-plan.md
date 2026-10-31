# Exact-load diagnostic for the frozen Oseen case

The fixed Oseen test fails its nodal velocity-refinement and fine pressure
gates, and post-hoc volume errors remain large. Before changing production
code, independently reassemble its uncondensed MINI systems on the same frozen
2/3/4 meshes and initial fields. Replace only the P1-interpolated body-force
load by quadrature of the known continuous manufactured force. Keep the
previously observed velocity, boundaries, gauge, timestep, material and Oseen
linearization exactly fixed. Solve this counterfactual system and report nodal
and volume velocity/pressure errors against the same exact field, alongside the
original errors and difference between solutions. Evaluate the force integrals
with 8- and 12-point-per-axis Duffy/Gauss quadrature and require candidate
unknowns and metrics to agree within 1e-8 absolute. Independently check the
uncondensed algebraic residual and weak divergence. Preserve original failures,
inputs, scripts, hashes and bounded process records. This is a post-hoc
counterfactual on an observed manufactured problem, not a new acceptance gate,
proof of cause, production result, or validation on real anatomy. Per-process
limits: 120 s, 2 GiB RSS, 256 MiB output, 2 GiB free disk.
