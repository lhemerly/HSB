# Periodic wall control at the holdout angle and time steps

The N=16 pressure-port result remains sensitive to timestep/relaxation even in
f64, under multiple fraction bounds, and when pressure is reversed. Compare a
separate periodic body-force channel at the same atan(2/3) angle, lattice phase,
width, fluid properties, duration and step counts (363, 726, 1452), alongside
an aligned periodic control. This removes pressure ends but changes forcing and
periodic topology, so it is not a one-variable experiment and cannot prove an
individual cause. The original failed pressure-port studies remain unchanged.

Use N=16, h=0.004/16 m, and a periodic [3N,2N,4] lattice. For the rotated case,
the transverse coordinate is (((3*(iy+0.5-0.23)-2*(ix+0.5+0.17)) mod 6N)
*h/sqrt(13)); retain centers 0<r<0.004 m. This stripe is periodic across both
Cartesian seams. The aligned control uses r=(iy+0.5-0.23)h. Apply body force
along lattice x with axial component 100/1060 m/s², and initialize the
transverse hydrostatic pressure and zero lattice momentum as in the earlier
wall control. No pressure nodes or anatomical data are used. All other
conditions and the independently evaluated transient Poiseuille reference
remain fixed.

Before observation require, separately for each orientation/backend, that
1x-to-2x and 2x-to-4x velocity-field differences normalized by the analytical
velocity norm are each <=2%, and the second is no larger than the first. Each
run must also have velocity L2 and nominal cross-sectional flow errors <=5%,
transverse velocity norm <=1% of reference norm, closed mass drift <=1e-4 and
Mach <=0.15. Report mean-free hydrostatic pressure errors and their timestep
changes without a new pressure gate. Require CPU/Vulkan population <=2e-7,
velocity <=1e-4 m/s and pressure <=0.001 Pa for each pair. Preserve any failures.
The changed timestep also changes BGK relaxation; this is not pure temporal
order or a pressure-end validation. A passing wall control would support, but
not prove, investigating the removed pressure ends as a contributor.

Independently reconstruct all masks, periodic pull sources, hydrostatic seed,
forced f64 first step, final fields, closed mass and analytical reference;
verify the archived pressure-run/audit hashes. Record parameters, source and
output hashes, resource use and failures. Use <=180 s and 2 GiB RSS per process,
<=128 MiB explicit GPU buffers, >=1 GiB VRAM headroom, <=100 MiB/file, <=1 GiB
output and <=1800 s campaign. This synthetic control does not authorize an
anatomical pressure run or support a clinical claim.
