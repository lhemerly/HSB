# Pressure inlet and outlet: first CPU experiment

Fix this protocol before implementation and observation. The current centered
solver's periodic body-forced channel does not test a pressure boundary.
Implement an isolated CPU-only research prototype with aligned pressure inlet
and outlet planes, stationary half-way bounce-back walls, periodic spanwise
direction, D3Q19 BGK collision, and no body force. Use a non-equilibrium
extrapolation boundary following the [Guo–Zheng–Shi pressure-boundary idea](https://cpb.iphy.ac.cn/en/article/doi/10.1088/1009-1963/11/4/310):
after updating interior cells, set each boundary node's distribution to the
equilibrium at prescribed density and adjacent-interior velocity plus the
adjacent-interior non-equilibrium distribution. Fix the algorithm and wall
corner precedence; do not adapt it to observed results. It is an experiment,
not a production inlet/outlet or coupling interface.

Use H=0.004 m, reference density 1060 kg/m³, viscosity 0.004 Pa s, and
physical pressure gradient -100 Pa/m. Pressure-plane nodes lie at x=0 and
x=(N-1)h, h=H/N; pressure is +50*(N-1)h Pa at the inlet and its negative at
the outlet relative to the declared reference. Thus plane separation varies
slightly across grids, but the pressure gradient is fixed. Walls lie at y=0,H
with fluid nodes centered in y, and z is periodic. Initialize an equilibrium
lattice with zero velocity and the exact linear pressure profile; set pressure
through the lattice equation of state. Compare interior planes to the
independent transient fully developed planar Poiseuille series at T=0.2 s.
Run N=8,16,32 with steps 91,363,1450 and N=16 with 726 and 1452 steps. This
is joint spatial/time refinement and fixed-grid time/relaxation sensitivity,
not a pure temporal order test. Record all SI conversions, pressure gauge,
boundary positions, initial and final density, velocities, populations,
oriented boundary link transfers, collision mass change and resource use.

For every CPU case require finite positive densities and populations, Mach
<=0.15, process <=120 s and RSS <=2 GiB. Require the N=32 interior velocity
relative L2 error <=0.05, relative pressure-profile L2 error <=0.10, final
inlet/outlet volume-rate errors <=0.10 versus the analytical flow, and
transverse velocity <=0.01 of axial analytical velocity norm. Require both
velocity and pressure errors to decrease on each grid refinement, velocity
error ratios >=1.25, and fixed-grid 2x-to-4x velocity difference <=0.02 of
the analytical velocity norm and no larger than the nominal-to-2x difference.
Account for density storage: integrated inward link transfer through both
interior/boundary planes plus independently accumulated collision mass change
must equal interior mass change within 1e-8 of initial interior mass. Do not
assert instantaneous zero net flow in a weakly compressible transient.

Before physical runs, verify a nonuniform one-step test against a separately
implemented f64 stream, collision and boundary reconstruction, every
population within 2e-7 absolute, and independently verify oriented interface
link transfers to 1e-10 lattice-mass units and collision mass change to the
same absolute tolerance. At final time reconstruct fields, pressure and all gates from
saved populations in a separate audit. Preserve source and binary hashes,
initial and final fields, failures and measured resource use. Limit campaign
to 1800 s and output to 1 GiB. No GPU performance or parity claim is implied by
this first CPU feasibility test. If it fails, retain the result without changing
its gates. This does not resolve the original Beltrami pressure-refinement
failure or validate general geometry, anatomy, FSI or clinical use. No upload.
