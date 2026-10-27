# Bounded adaptive stopping for density-relaxed initialization

Fix this plan before implementing and running it. The density-relaxed
prototype took 66.76 s on the 48³ mixed case with `2*N*N` iterations. This
experiment tests a deterministic bounded stopping rule against those exact
fixed-iteration results. It changes neither the solver nor the frozen failed
Beltrami benchmark, and is not an anatomical or clinical validation.

Use the existing f64 stream/collision and velocity/mean-density projection
unchanged. Starting at iteration 32 and every 32 iterations thereafter,
compute the L2 change from the previous checkpoint divided by the L2 change
from the original seed. Stop only after two consecutive checkpoint ratios are
<=1e-5. A denominator <=1e-15 is indeterminate and cannot satisfy the rule.
Cap iterations at the existing `2*N*N`; if the rule is not satisfied by the
cap, retain the fixed-iteration result and report `fixed_fallback`. Preserve
the final and the two preceding checkpoint arrays, all checkpoint ratios,
iteration count, stop reason, target moments, hashes and timings. This is a
practical residual test, not a general proof of convergence.

Use the five already-tested mixed-holdout seeds (N=12,24,48 nominal and
N=24 at 2x/4x steps) and the three original Beltrami seeds at N=8,16,32.
Run each adaptive seed on the archived CPU and hardware Vulkan voxel solvers.
Use the identical saved spectral or analytical references and fixed-run
outputs. Before accepting a comparison, require positive finite populations,
mean density error <=1e-12, and maximum lattice-velocity error <=1e-12 before
and <=2e-7 after f32 rounding. Independently recompute the two final checkpoint
ratios and the stopping decision from saved f64 arrays.

For every run, require the adaptive-to-fixed final velocity difference <=0.001
of the corresponding reference velocity norm and pressure difference <=0.005
of its gauge-free reference pressure norm, on each backend. Recheck the fixed
holdout's spatial-refinement and accuracy, N=24 pressure/velocity sensitivity,
and CPU/Vulkan parity requirements without changing their thresholds. Apply
the original Beltrami fine, refinement and parity checks to the already-observed
case and report any failure. All errors, stop decisions, fallback cases, and
failed gates remain visible. A match to the fixed initializer does not
independently establish accuracy or general convergence.

For a fair cost comparison, rerun the 48³ mixed fixed initializer using the same
current executable, seed, machine, and resource limits, and compare measured
whole-process wall times. Verify its f32, f64 and halfway arrays against the
archived fixed output. Declare the speed goal met only if the adaptive 48³
initializer is at least 1.5 times faster and the numerical checks pass. Report
solver times, CPU initialization, full process, memory and repeatability limits
separately; do not describe solver-only timing as end-to-end GPU performance.

Bound each initializer/solver process to 120 s and 2 GiB RSS, GPU explicit
buffers to 128 MiB, at least 1 GiB GPU headroom, campaign time to 1800 s and
output to 1 GiB. Preserve source/binary, seed, result and original-audit hashes
and all failures. All work remains synthetic and local.
