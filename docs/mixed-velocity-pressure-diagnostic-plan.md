# Mixed-flow velocity-derived pressure challenge

Apply the existing periodic projected, two-thirds-filtered velocity-to-pressure
diagnostic to all 20 archived mixed-flow runs: equilibrium and
continuity-corrected starts on CPU and hardware Vulkan at 12, 24, 48 nominal
grids and 24-grid 2× and 4× step counts. The method and fields are already
observed; this is a separate-field challenge to the Beltrami observation, not
an untouched patient or prospective holdout and not an accepted solver change.
Preserve the original mixed corrected-start pressure time-sensitivity failure
and the original Beltrami pressure-refinement failure.

Verify the archived mixed-campaign and its independent audit, the archived
72³/40-step incompressible reference and its converged reference audit, and all
used field/report hashes. Fourier-resample that reference to 12, 24 and 48
cell-center grids using the already independently checked resampling method;
verify selected samples on each grid against an independently summed Fourier
interpolation. Compare the mean-free lattice density pressure and the
velocity-derived Poisson pressure against the *same unfiltered resampled
reference pressure*. Report original and projected velocity errors, projection
changes, pressure errors, CPU/Vulkan differences, and fixed-grid step
sensitivities for both starts. Sampling and normalization match the frozen
benchmark; the diagnostic is not allowed to fit or alter reference fields.

Before field comparisons, require the established analytical and invalid-input
formulation tests, exact reconstruction of all 20 frozen EOS pressure and
velocity errors within 1e-10, finite fields and projected divergence/Poisson
residual <=1e-10. Cross-check actual N=12 equilibrium and corrected fields on
both archived backends with a separately implemented direct 12³ Fourier
transform <=1e-10 relative to the respective reference norms. Use independent
arithmetic to verify stored errors and comparisons. These are formulation and
data-integrity checks; do not set post-observation improvement gates or change
original benchmark criteria. Record inputs, outputs, source hashes, local time
and memory, and preserve all failed results. This periodic synthetic reference
shares incompressible assumptions with the diagnostic; neither establishes
anatomical, clinical or general pressure-boundary accuracy.
