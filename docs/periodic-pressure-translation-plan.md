# Periodic pressure translation-invariance correction

The existing periodic diagnostic's momentum flux contains a uniform background
velocity. In exact arithmetic that background cannot affect the mean-free
pressure of the projected, divergence-free periodic velocity. With finite
precision it can swamp the fluctuating quadratic pressure while the Poisson
residual remains small. This plan tests a numerical correction, not new solver
physics or a clinical model.

Subtract one exactly represented input sample before the FFT, project and
filter the difference, use that difference for the quadratic pressure source,
and restore the constant in the returned velocity and divergence normalization.
The periodic divergence-free identity makes this translation exact in real
arithmetic. Preserve the input, cancellation, finite-arithmetic checks, feature
gating, cell bound and unchanged lattice pressure behavior.

Before modification, test 12³ analytic Taylor–Green velocity with amplitude
0.005 m/s and drift `(100,-75,25) m/s` and require pressure relative L2 error
below 1e-9. Retain the observed failing result. The large drift is a numerical
stress, not a physiological scenario. Also test amplitude 1e-6 m/s with drift
`(0.5,-0.375,0.125) m/s`; require relative pressure error below 1e-9, accounting
for rounding already present in the input. Test zero drift, odd and even grids,
constant flow, projection, cancellation and invalid values as before.

After the change rebuild the release fixture and rerun parity against all 30
frozen Beltrami and mixed fields with the original 1e-9 normalized pressure and
velocity tolerances, retaining historical evidence separately. Compare old and
new outputs on these analytical numerical stresses and record input quantization,
source and binary hashes; report Poisson residual separately from pressure error.
Run relevant Rust 1.88 and default tests and Clippy, and check feature isolation.
Reaudit the previous translated ABC results against its own saved executable and
source snapshots, recording current source drift rather than changing the old
results. No prior failed lattice gate is reclassified.
