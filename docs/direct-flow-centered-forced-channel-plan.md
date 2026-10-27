# Centered populations with forcing and stationary walls

This plan is fixed before implementing or running this extension. Previous
centered-population CPU/Vulkan results cover unforced periodic flow only. This
experiment adds uniform Guo forcing and stationary halfway bounce-back to the
isolated research examples, keeping the ordinary solver unchanged.

Use the original channel's exact saved f32 populations, density, viscosity,
domain, acceleration, wall orientation and timesteps. Extend the existing f64
reference with the same f32-rounded weights and coefficients. Starting from the
same arrays, run CPU centered-f32, hardware Vulkan centered-f32 and f64 CPU at
N=8,16,32 at 0.2 s, plus N=16 at twice and four times the nominal steps. Use
the original transient planar Poiseuille reference and its cross-section mean.
Pressure is an imposed affine gradient, not an independently solved inlet or
outlet pressure. Compare the stored force and half-force momentum conventions
with the ordinary solver. All arrays and source snapshots remain local.

Before the campaign, run one forced, walled step from the original nonuniform
N=8 seed. Independently reconstruct all f64 populations by stream, bounce-back,
Guo forcing and collision, using f32-rounded constants; require the f64 runner
to agree within 2e-14 absolute and each centered CPU/GPU runner within 2e-7.
Also replay one archived unforced periodic Beltrami case with all three new
executables and require numerical arrays to match the previous centered campaign
bit for bit. Retain failures; never turn a failed preflight into a pass.

On all five channel cases, require finite populations and fields, positive
density, Mach <=0.15 and relative mass drift <=0.002; CPU process RSS <=2 GiB,
GPU buffers <=128 MiB, sampled device-wide GPU headroom >=1 GiB, individual
wall <=120 s, total <=1800 s and output <=1 GiB. Compare centered CPU and GPU
against f64 velocity and against each other: relative L2 differences <=0.005 of
the analytical velocity norm and maximum component difference <=1e-4 m/s;
use identical input bytes. On each backend independently require original
channel gates: N=32 velocity and flow errors <=5%, transverse velocity <=1%,
monotonic spatial velocity and flow refinement with velocity ratios >=1.25,
and fixed-grid velocity 2x-to-4x difference <=2% and no larger than the
nominal-to-2x difference. Record boundary flux signs and zero net periodic flux.

Independently reconstruct final moments, forcing shift, analytical errors and
gates from the saved states and verify every source and output hash. Report
CPU/GPU/f64 time, memory and differences, plus initial and final mass drift.
These are synthetic already-observed channel cases, not a new anatomy or clinical
validation, a general FSI solver, or an accepted fix for the original Beltrami
failure. The centered update remains experimental; no upload or publication.
