# Independent analytical pressure check: Taylor–Green vortex

This plan is fixed before creating the cases or running the comparison. It tests
the reusable voxel adapter on a second analytical velocity and pressure field,
distinct from the previously observed Beltrami flow. The velocity is two-
dimensional and is repeated in z on a three-dimensional periodic lattice; it
does not establish general three-component or anatomical-flow accuracy.

Use a cubic periodic domain of side H=0.004 m, density 1060 kg/m³, dynamic
viscosity 0.004 Pa s, A=0.004 m/s, k=2π/H and no body force. At cell centers,
the exact incompressible solution is

```text
u = A sin(kx) cos(ky) exp(-2 nu k² t)
v = -A cos(kx) sin(ky) exp(-2 nu k² t)
w = 0
p - mean(p) = rho A²/4 [cos(2kx)+cos(2ky)] exp(-4 nu k² t)
```

Pressure is reconstructed from the weakly compressible lattice equation of
state and compared after removing the mean. The sign follows directly from the
momentum equation for the stated velocity orientation. See the
[solids4foam Taylor–Green verification case](https://github.com/solids4foam/solids4foam/blob/master/tutorials/fluids/decayingTaylorGreenVortex/README.md);
its displayed pressure expression has a different convention and should not be
copied without checking the momentum equation. Independently check divergence
and both momentum components by finite differences before the simulation.

Use N=8,16,32 with steps=23,91,363 respectively and T=0.05 s, plus N=16 at
182 and 364 steps. These are joint space/timestep refinement and a fixed-grid
time/relaxation sensitivity check, not an isolated time-order study. Generate
two initial states from the same analytical density `1+3*(dt/h)^2*p/rho`:
equilibrium velocity, and the previously specified continuity perturbation
`delta_u=-nu*grad(rho_relative)/rho_relative`. The latter changes the exact
incompressible initial velocity slightly. No stress correction or fitted
factors. Preserve both candidates and do not select or tune after observation.

Run each input using all-fluid voxel CPU and actual hardware Vulkan, together
with the separate f64 CPU lattice reference using the same f32 initial
populations, f32-rounded weights and relaxation. Use the original acceptance
limits independently for each initial condition and backend: finite populations,
positive density, Mach <=0.15, mass drift <=0.002; fine-grid velocity L2 <=5%,
gauge-free pressure L2 <=20%, discrete divergence <=0.05; velocity errors
decrease with both refinement ratios >=1.25 and pressure errors decrease on
each refinement. At N=16, the 2x-to-4x velocity difference must be <=2% of the
reference norm and no larger than the nominal-to-2x difference. Report pressure
time sensitivity separately. Require CPU/Vulkan velocity relative L2 <=0.005 of
the reference norm and maximum component difference <=1e-4 m/s; also compare
each pressure and velocity with the f64 lattice result and report the differences.

Require actual Vulkan hardware, bounded 120 s/run, 2 GiB process peak RSS,
128 MiB explicitly allocated GPU buffers, 1 GiB sampled device-wide VRAM
headroom, total 1800 s and 1 GiB output. Re-run one frozen circular-tube case
on CPU and Vulkan and require bit-for-bit shifted-population replay. Record
source hashes, initial/final arrays, all failed checks, resources and timings.
Independently reconstruct populations, fields, analytical equations and gates.
No original Beltrami failure is changed, no anatomical or clinical acceptance
is implied, and no patient data, upload or publication is involved.
