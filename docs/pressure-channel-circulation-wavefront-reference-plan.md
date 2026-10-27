# Wavefront-corrected continuous reference follow-up

Freeze before evaluation. The continuous Laplace transmission-line formulation
passed its transform-algebra and isolated-channel checks, but its Euler inverse
failed both the delayed-step test and port-flow inversion convergence. The two
finite-volume references also failed their predeclared port-flow refinement
checks. Preserve all three failures and their audits.

For the same linear continuum vessel, analytically remove the leading flow jumps
at the one-way and round-trip wave arrival times from the Laplace-domain port
flows before inversion; add those jumps back at their exact arrival times. Derive
their amplitudes from the high-frequency characteristic admittance, endpoint
resistance, initial reservoir pressures and physical viscous attenuation. Do
not change the physical model, the requested sample times or any original
acceptance threshold. The pressure, channel-flow and smoother remainder are
still inverted numerically. Do not claim convergence at the discontinuities.

Use Euler inversion settings (A=18.4,n=128,m=64), (A=22,n=256,m=128), and
(A=22,n=512,m=256). Before using the reference, require the same <=1e-5
absolute checks for known constant, exponential, sinusoidal and delayed-step
functions; the delayed-step test must exercise the explicit jump subtraction.
Require normal-to-fine maximum normalized phase difference <=0.002 and
fine-to-finer <=1e-5 and <=normal-to-fine; require 32-to-64 mode differences
<=0.002, closed storage drift <=1e-12 m³, and agreement of the isolated-channel
limit with its previously converged reference <=1e-6 normalized. Preserve the
previous failed inversion unchanged. Independently check the transmission-line
algebra using the four-equation endpoint system, the jump formulas, and all
saved outputs using separately implemented Euler summation.

Only a reference and independent audit passing every gate may support the
originally planned lattice/refinement comparison. Otherwise preserve the failed
result and leave physical accuracy unresolved. Each process is limited to 120 s
and 2 GiB; the campaign is limited to 1800 s and 1 GiB output. This linear
reference does not establish nonlinear, clinical, anatomical, general coupling,
or FSI validation.
