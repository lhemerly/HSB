# Periodic oblique wall isolation: fixed follow-up

The frozen pressure-end challenge failed. Test whether a similarly oriented
staircase wall, by itself, can sustain the same transient axial Poiseuille flow
when both pressure ends are removed. This is a separately declared synthetic
control, not a repair or replacement for the failed pressure-port benchmark.

Use a periodic Cartesian lattice [4N,2N,4], h=0.004/N m, N=8,16,32,
steps=91,363,1450, T=0.2 s, density 1060 kg/m³ and viscosity 0.004 Pa s.
The aligned channel is the band 0<y<H, periodic axially and spanwise. The
oblique channel is a continuous periodic stripe whose transverse coordinate is
r = (((2*(iy+0.5) - (ix+0.5)) mod 4N) * h / sqrt(5)), with fluid centers
0<r<H. The stripe closes across both Cartesian seams and has the same
atan(1/2) orientation and width as the original challenge; the wall phase,
periodicity, topology and end treatment differ, so this is not an exact
one-factor replay. No pressure nodes are present and solid links bounce back.

Use uniform body force along lattice x. Set a_x=100/(rho*cos(theta)) so its
axial projection is the same 100 Pa/m divided by density as the pressure
gradient in the frozen challenge. The transverse force is balanced by the
initial hydrostatic pressure p(r)=-100*tan(theta)*(r-H/2) Pa; aligned p=0.
Initialize the f32 shifted equilibrium populations from this pressure and zero
lattice momentum (physical velocity includes the solver's half-force correction).
Compare numerical axial velocity to the exact start-from-rest planar Poiseuille
series at 0.2 s. Reconstruct the fluid topology, every saved field, the forced
one-step f64 result, hydrostatic seed, and mass independently. Use legacy
collision and matched CPU/Vulkan.

Before running, fix the following gates: each backend's N=32 velocity L2 and
cross-sectional flow errors <=5%, transverse velocity norm <=1% of analytical
axial norm, velocity error decreases on each grid with both improvement ratios
>=1.25, total closed-domain relative mass drift <=1e-4, and Mach <=0.15.
CPU/Vulkan maximum final population difference <=2e-7, velocity <=1e-4 m/s,
and pressure <=0.001 Pa. Record pressure error against the hydrostatic
reference as an explanatory metric without defining a new pressure gate. A
successful body-force control would support—but not prove—the hypothesis that
pressure-end handling dominates the earlier failure; a failure leaves wall,
forcing, and other effects open. Do not infer clinical or anatomical accuracy.

Use <=180 s and 2 GiB RSS per process, <=128 MiB explicit GPU buffers, >=1 GiB
device-wide headroom, <=100 MiB/file, <=1 GiB campaign output and <=1800 s
total. Preserve exact source snapshots, inputs, hashes, failed cases and an
independent audit. Do not run the coronary source domain.
