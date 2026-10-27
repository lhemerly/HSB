# Oblique pressure-port channel: fixed exploratory protocol

Test the present single-axis pressure-node algorithm against an independent
transient planar Poiseuille reference, rather than using node counts as proof of
accuracy. Use two synthetic, rigid, straight channels: an aligned control and
one rotated by atan(1/2) in the lattice x-y plane. The width is H=0.004 m,
length L=4H, density 1,060 kg/m³, dynamic viscosity 0.004 Pa s, pressure
gradient -100 Pa/m, end pressures +/-0.8 Pa, and duration 0.2 s. The z
(spanwise) direction is periodic with four lattice cells; all other exterior
nodes are solid. The prescribed analytical profile is fully developed and
uniform in z. The finite pressure ends and staircase wall/port shapes can
introduce entrance effects or errors; report them rather than asserting the
continuous formula satisfies the discrete problem.

Use spacing H/N with N=8,16,32 and 91,363,1450 steps respectively. Cell centers
are a fixed Cartesian grid centered on the continuous channel. Classify original
fluid centers by 0<s<L and 0<r<H in channel coordinates, and analytically trace
every incident D3Q19 fluid-to-solid segment against the four 2D channel edges.
Select a solid ghost candidate only if it is touched by a port-labeled link,
every fluid-to-ghost link exits through the same unambiguous cap, and exactly
one incident link is an axis direction. Reject ties and wall/port collisions.
The periodic z coordinate is deliberately synthetic; this independently built
fixture exercises the same admission rule but is not a call to the tetrahedral
source mapper, which rejects outer fluid cells. Record all candidate counts,
reasons, selected nodes, original mask and topology. Do not change the mapping
policy or anatomical eligibility based on this experiment.

Initialize every compact cell at zero velocity with the linear continuous
pressure at its center (including exterior ghost centers), then prescribe the
constant cap pressures. Use legacy collision on matched CPU and Vulkan paths.
Save initial, first-step and final populations, dense indices, pull sources,
masks, node triples, output fields and per-step transfers and collision mass.
A separate audit must reconstruct the fixture's geometry, mask and every ghost
candidate independently; verify pull topology and one-step f64 populations,
reconstruct at least the first nonzero mass ledger, and calculate all numerical
metrics from saved states. The independent series is the standard start-from-rest
Poiseuille solution with odd Fourier terms; check its zero-time and steady
limits and integrated flow separately.

Use the central half-length 0.25L <= s <= 0.75L and original interior centers
for normalized L2 velocity and pressure errors and transverse-to-reference
velocity norm; compare last-step port mass transfers / (density * dt * span)
to the analytical flux per unit span. Before observation set the gates: N=32
velocity error <=0.05, pressure error <=0.10, both port-flow errors <=0.10,
transverse velocity <=0.01 of analytical velocity norm, velocity and pressure
errors decrease with each refinement, and velocity error improvement ratios
>=1.25. Evaluate these gates separately for aligned and rotated cases. CPU and
Vulkan corresponding saved populations must differ <=2e-7, velocity <=1e-4 m/s,
pressure <=0.001 Pa, and per-step per-port transfers/collision <=1e-11 kg;
relative storage-aware ledger <=1e-8 and Mach <=0.15. A physics gate failure is
a result, not an excuse to change thresholds. Joint refinement changes both
space and time; this protocol does not establish a pure spatial or temporal order.

Predeclare <=180 s and 2 GiB RSS per process, <=128 MiB explicit GPU buffers,
>=1 GiB device-wide VRAM headroom, <=100 MiB per file, <=1 GiB total output and
<=1800 s campaign. Preserve source and binary hashes, results, and unsuccessful
attempts locally. No anatomical simulation, clinical use, or repair comparison
is implied by this experiment.
