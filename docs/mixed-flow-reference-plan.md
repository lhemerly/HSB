# Independent periodic incompressible reference for mixed 3D flow

Fix this plan before generating the time-dependent reference. Its purpose is
to challenge the existing lattice solver and experimental periodic continuity
initializer on a mixed three-dimensional field. The initial field was already
used in algebraic formulation checks, but neither its time-dependent reference
nor a lattice-solver outcome has been observed. This is not an anatomical or
clinical benchmark and does not alter the failed frozen Beltrami test.

Use a separate, double-precision, fully periodic incompressible Navier–Stokes
pseudospectral solver with rotational nonlinearity, Fourier divergence-free
projection, two-thirds dealiasing, and a fourth-order integrating-factor RK4
scheme with exact viscous decay over each step. This avoids imposing an
explicit diffusive timestep restriction at the reference resolutions. Compute pressure from
the incompressible pressure Poisson equation, with zero spatial mean. Record
SI parameters and save the complete final velocity and pressure arrays.

Use box length 0.004 m, density 1060 kg/m³, kinematic viscosity
0.004/1060 m²/s and physical time 0.04 s. Initial velocity is the existing
mixed field with amplitude 0.005 m/s:

```text
u = A*(sin(z)+0.3*cos(2y), 0.7*sin(x)+0.2*cos(z),
       0.4*sin(y)+0.1*cos(2x)), angles = 2*pi*position/L
```

All quantities are evaluated at voxel centers. Analytically verify this
implementation using independent Beltrami and two-dimensional Taylor–Green
velocity and gauge-free pressure solutions, at N=24, 40 RK4 steps, and the
same duration and physical parameters. Both relative L2 errors must be <=1e-5
for each field and both velocity and pressure. Require initial and final
normalized Fourier divergence <=1e-10, finite values and mean pressure <=1e-12 Pa.

For the mixed field run N=48 with 20, 40 and 80 steps and N=72 with 40 steps.
Fourier-resample onto the N=24 cell centers, with the cell-center phase shift
explicitly accounted for. Relative to the norm of the N=48/80 result, require
20-to-40 and 40-to-80 velocity and pressure differences to decrease, and the
40-to-80 velocity difference <=0.001 and pressure difference <=0.005. The
N=48/40 to N=72/40 velocity difference must be <=0.001 and pressure difference
<=0.005. Require finite outputs and normalized divergence <=1e-10 for all runs.
If reference gates fail, retain the data and do not claim a validated reference.
These checks demonstrate convergence on this one synthetic flow, not universal
independence or validation of an anatomical model.

Before comparing the lattice solver, separately freeze its grid, time-step,
initializer, resource and acceptance criteria. Preserve source and result
hashes, exact parameters, per-run elapsed time and peak RSS. Limit each process
to 120 s, 2 GiB RSS, campaign to 1800 s and disk output to 1 GiB. Avoid patient
data, remote computation, upload and publication.
