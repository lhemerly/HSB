# Opt-in mass correction on the frozen 3D Beltrami cases

Compare the centered voxel solver's legacy and opt-in rest-mass-corrected
collision on the five already-observed periodic Beltrami cases from the frozen
[nonlinear benchmark](direct-flow-beltrami-plan.md): N=8/23, 16/91, 32/363
steps and N=16/182 and 16/364 steps, all at 0.05 s. Use the identical archived
ordinary f32 initial populations, weights, H=0.004 m, rho=1060 kg/m³, dynamic
viscosity 0.004 Pa s and no force. Convert inputs to centered populations only
when exactly reversible. Use all-fluid periodic masks without link barriers.
Run legacy and corrected modes on CPU and actual hardware Vulkan, with identical
inputs and config. The analytical divergence-free Beltrami velocity and
mean-free pressure are the original unfitted references. The archived rounded-
weight f64 outputs are an existing precision comparator, not an independent
physical case. Preserve the original solver's failed refinement result.

Evaluate predeclared gates separately for each mode and backend: all runs
complete and commit (Mach <=0.15, relative mass drift <=0.002), fine N=32
velocity <=5% and mean-free pressure <=20% relative L2, velocity errors strictly
decrease with ratios >=1.25, and pressure errors strictly decrease at every
8→16→32 refinement. At N=16 the normalized velocity difference between 2× and
4× steps must be <=2% and no larger than the nominal-to-2× difference; report
pressure timestep sensitivity without adding a new threshold. Fine-grid
nondimensional centered-difference divergence <=0.05. Require CPU/Vulkan
velocity differences <=0.5% of analytical norm and <=1e-4 m/s maximum
componentwise on every case, and CPU/Vulkan mean-free pressure differences
<=0.5% of analytical norm. Compare all outputs against the archived f64 fields,
requiring velocity <=0.5% and pressure <=1% of analytical norms. Report legacy
and corrected signed net mass drifts, field differences and original source
array equality without presuming that voxel and archived standalone paths are
bit-identical. Separately require corrected relative mass drift <=1e-4 and a
10-fold decrease in absolute net mass drift at N=16/364 on each backend;
record failure when a legacy denominator is zero.

Run a one-step check against independently reconstructed f64 stream/collision
before the campaign, including distinct corrected and legacy rest-population
semantics. Independently reconstruct every final pressure and velocity from the
stored centered populations, verify f32 inputs and reported diagnostics, then
recompute the reference, comparisons, divergence and every fixed gate. Keep all
failures, do not tune parameters or replace frozen results. Per-process caps:
120 s, 2 GiB process RSS, explicit GPU buffers <=128 MiB, 1 GiB device-wide
VRAM headroom, output <=1 GiB and campaign <=1800 s; record CPU/GPU timings,
resource measurements, exact binary, sources and SHA-256. A result on these
previously observed periodic solutions is not an independent held-out, general
boundary, anatomical, FSI or clinical validation; an absence of monotone
pressure is not relabeled a pass.
