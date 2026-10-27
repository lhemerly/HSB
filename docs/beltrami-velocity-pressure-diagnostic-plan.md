# Frozen Beltrami velocity-to-pressure diagnostic

The original 8/16/32 pressure-refinement gate failed. Test whether the saved
velocity fields imply a different incompressible pressure trend from the saved
lattice equation-of-state pressure. This is a post-processing diagnostic on
already-observed fields, not an independent holdout, accepted solver change or
replacement for the frozen pressure gate.

Use all ten archived Beltrami runs (CPU and hardware Vulkan at nominal 8, 16,
32 grids and 16-grid double/quadruple steps). Verify archived result, plan and
all used velocity/density/report byte hashes before reading them; preserve the
original failure and do not rerun or modify its files. Work in SI, with the
original periodic length, density and exact final time. Reconstruct original
mean-free equation-of-state pressure from saved density exactly as the frozen
audit did. Compute an independent mean-free incompressible pressure from each
velocity via periodic Fourier Helmholtz projection, a strict two-thirds mode
cutoff in the input and quadratic products, and the divergence of the momentum
flux: `-k² p_hat = rho * k_i*k_j * FFT(u_i*u_j)`. Treat the zero Fourier mode
as gauge zero, and use a consistent `(z,y,x)` array / `(x,y,z)` component
mapping. The projection changes the supplied velocity and the recovered field
omits compressible/acoustic pressure, boundary conditions, forcing and any
nonperiodic physics. Label it diagnostic and report the change it makes to the
velocity.

Before analyzing archived results, verify the exact Beltrami field at t=0.05 s
on N=8,16,32: after projection and filtering, velocity and mean-free Poisson
pressure must match the analytic field to relative L2 <=1e-10, and the relative
spectral Poisson residual <=1e-10. Require divergence after projection normalized
as `H*rms(div u)/rms(u)` <=1e-10 and finite outputs for all runs. Compare the
independent FFT implementation against a separately coded direct discrete
Fourier calculation on N=8 selected modes and samples (<=1e-10 relative to the
relevant norms). Reconstruct the frozen EOS errors against the analytic
solution to <=1e-10 absolute relative-error difference. These are formulation
and data-integrity gates only; report all observed pressure and velocity errors,
CPU/Vulkan differences and timestep sensitivity without introducing a
post-observation success threshold or declaring an accepted pressure method.
Record source/input hashes, timing and memory. No patient data, upload or
publication is involved.
