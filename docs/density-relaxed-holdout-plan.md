# Density-relaxed initializer on a new mixed periodic flow

Fix this plan after the candidate passed exploratory checks on the observed
Beltrami grids and before computing this new flow. Test a distinct periodic
three-dimensional initial field, without changing the candidate algorithm or
selecting coefficients based on its result. The original Beltrami failure is
not reclassified, and this synthetic test does not establish anatomical or
clinical validity.

Use the same L=0.004 m, rho=1060 kg/m³, nu=0.004/1060 m²/s and T=0.04 s as
the earlier mixed test. At voxel centers use the new divergence-free velocity

```text
u = 0.0045 * (sin(z)+0.25*cos(2y),
               0.75*sin(x)+0.2*cos(2z),
               0.4*sin(y)+0.3*cos(2x)) m/s
angles = 2*pi*position/L
```

Use a separate incompressible Fourier reference with the same previously
verified dealiased operator, exact viscous integrating factor and RK4 stages.
Before interpreting lattice results, compare N=48 with 40 and 80 steps and
N=72 with 40 steps, sampled with phase-correct cell-center interpolation.
Require their N=24 velocity differences <=0.001 and pressure differences
<=0.005 of the N=48/80 reference norms, and finite fields and normalized
divergence <=1e-10. The earlier analytical spectral checks must remain
source- and hash-verified. Report the actual discrepancies and sampling.

For N=12,24,48 and steps 41,164,653, plus N=24 with 328 and 656 steps, build
standard f32 equilibrium seeds from this initial velocity and its
incompressible pressure-Poisson field. Compare the original equilibrium seed
with the same density-relaxed algorithm and `2*N*N` iteration count as the
[candidate plan](density-relaxed-lattice-initializer-plan.md). Use identical
seed bytes across each CPU/Vulkan pair. Check the fixed-point half/full
criterion, one-step independent reconstruction, positivity, mean mass and
velocity preservation with the same preflight thresholds as that plan.

Use the N=72/40 reference sampled onto each lattice grid. Require, for each
variant and backend, finite positive density and populations, Mach <=0.15,
relative mass drift <=0.002, finest-grid velocity error <=0.05, pressure error
<=0.20 and normalized divergence <=0.05. Require both errors to decrease at
each grid refinement and velocity refinement ratios >=1.25. For the candidate
also require its finest-grid pressure error to be <= the matched uncorrected
control. At N=24 require the 2x-to-4x velocity difference <=0.02 and pressure
difference <=0.05 of the reference norms, each no larger than its respective
nominal-to-2x difference. This changes relaxation and is not a pure temporal
order test. Require CPU/Vulkan velocity difference <=0.005 of reference norm
and max component <=1e-4 m/s, pressure difference <=0.01 of reference norm,
and identical seed hashes. Apply and report the same physics checks for the
control; it may also pass.

Retain every run, failed gate and exact source/seed/reference/binary hash.
Bound each process to 120 s, 2 GiB RSS, GPU explicit buffers to 128 MiB and
1 GiB headroom, campaign to 1800 s and output to 1 GiB. No threshold, field or
candidate may be adjusted after observing this outcome. This is independent of
the candidate's selection on Beltrami but shares a family of synthetic periodic
fields and computational methods; it is not independent anatomy or clinical
evidence. No upload or publication is authorized.
