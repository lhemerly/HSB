# Forced circular tube on a voxel lattice

This plan is fixed before implementation and numerical runs. It extends the
isolated centered CPU/Vulkan research examples and separate f64 reference to a
rigid circular cross-section. It is an analytical verification problem, not a
patient vessel, a resolved pressure inlet/outlet, an arbitrary anatomical mesh,
or fluid-structure interaction.

Use a 0.004 m cubic lattice with periodic streamwise x direction. A node at
cross-section indices `(y,z)` is fluid when
`(2*y+1-N)^2+(2*z+1-N)^2 < (N/2)^2`; all other nodes are stationary solid.
The intended tube radius is R=0.001 m. Pull streaming at a fluid node reflects a
population from the opposite direction at that node whenever the upstream
neighbor is solid. This voxel/halfway bounce-back approximates, rather than
conforms to, the circular wall. Solid distributions are held fixed and excluded
from physical fields, mass accounting and error norms.

Set density 1060 kg/m³, viscosity 0.004 Pa s, streamwise uniform acceleration
100/1060 m/s², and start from zero physical velocity. Run N=12,24,48 until
T=0.06 s, with `steps=ceil(T*nu/(h²/30))` and `dt=T/steps`: 62, 245, 979
steps respectively. Use the same f32 initial populations, Guo forcing, and
f32-rounded relaxation and lattice weights for centered CPU, actual hardware
Vulkan, and the f64 CPU reference. Generate the seed once per grid through the
existing physical initializer; preserve its bytes and hash.

Compare against start-up Poiseuille flow in an exact circular tube. With
`j_k` the positive zeros of J0 and `a=100/1060`, the axial profile is
`a*R²/nu * [(1-r²/R²)/4 - sum 2*J0(j_k*r/R)*exp(-nu*j_k²*T/R²)/(j_k³*J1(j_k))]`.
The exact flow rate is `pi*R²*a*R²/nu * [1/8 - sum 4*exp(-nu*j_k²*T/R²)/j_k^4]`.
Find five zeros by bisection on the fixed disjoint brackets (2,3), (5,6),
(8,9), (11,12), (14,16), using system libm J0/J1. Check the fifth-mode tail
by comparing five and four terms, and independently verify the formula against
the radial diffusion equation, no-slip boundary and numerical area integration.
The Bessel zero convention follows [NIST DLMF 10.21](https://dlmf.nist.gov/10.21);
see also the [MIT start-up pipe flow example](https://web.mit.edu/10.34/www/ch4_Poiseuille_startup.htm).

Fix gates for each backend before execution: finite populations and fluid
fields, positive fluid density, Mach <=0.15, fluid relative mass drift <=0.002,
N=48 fluid velocity and total-flow relative error <=0.10, transverse velocity
relative to axial <=0.01, velocity errors decrease on 12→24→48 with ratios
>=1.1, and flow errors decrease at each refinement. Use voxel-cell area h²
for total flow; do not rescale the raster area to the exact circle. Quantify
geometric area error separately. Compare each centered velocity to f64 and
CPU to GPU with relative L2 <=0.005 of the analytical fluid-velocity norm and
max component difference <=1e-4 m/s; inputs must be byte-identical.

Before the full campaign verify a nonuniform forced one-step bounce-back update
independently against every f64 population (absolute tolerance 2e-14) and each
centered backend (2e-7), including at least one fluid-solid interface. Require
unchanged planar-channel and unforced-periodic outputs to replay bit for bit.
Preserve all failures. Per process cap 120 s and 2 GiB RSS, explicitly allocated
GPU buffers <=128 MiB, sampled device-wide VRAM headroom >=1 GiB, total wall
time <=1800 s, output <=1 GiB. Report CPU/GPU/f64 setup, solver, transfer,
readback, wall, device time and measured resources. Device-wide VRAM includes
other workloads and is not a per-process peak. Independently reconstruct fields,
fluid mass, boundary mapping, analytical metrics and gates after execution.
No patient data, upload, publication, general CFD or clinical acceptance.
