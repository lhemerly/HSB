# Local linearized modes of the oblique pressure-ghost update

Use the saved N=16 oblique half- and quarter-timestep topologies. Restrict to
the z-invariant subspace only after independently verifying that masks, pull
sources, pressure nodes and fractions repeat identically across all four
periodic z layers. Construct the analytic Jacobian of one f64 stream,
collision and ghost update at the all-zero shifted-population state, with the
saved constant pressure targets. Test both unchanged and wall-aware ghost
velocity. The zero state is not a fixed point under nonzero cap pressures, so
these are eigenmodes of one local Jacobian, not a proof of nonlinear
trajectory stability or a prediction that a mode grows along the full run.

Check analytic Jacobian-vector products against central finite differences
of the nonlinear update using deterministic vectors and perturbation sizes
`1e-5` and `5e-6`; require relative error <=1e-6. Use deterministic NumPy
Arnoldi with a 120-vector Krylov basis and up to three restarts, seeking
large-magnitude Ritz values. Independently recompute each reported eigenpair's
full Jacobian residual and accept an identified mode only if the relative
residual is <=1e-7. A verified mode with magnitude above 1.0001 is evidence
of amplification in this restricted local linearization. Failure to find a
mode does not prove stability or exhaust the spectrum; record nonconvergence
or any other failure without adjustment after observation.

Report candidate and unchanged results at both timesteps, including complex
eigenvalues, residuals, finite-difference checks, work and resource use. Save
the verified eigenvectors, inputs, source hashes and exact logs. Limits: each
process <=120 s and 2 GiB RSS, 100 MiB/file, 8 MiB output, campaign <=900 s
and >=24 MiB free before each process. No GPU, anatomical or clinical
validation follows.
