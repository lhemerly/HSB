# Pressure-ended periodic plug-flow control

Test pressure-end dynamics without solid walls or oblique geometry, using a
straight lattice-aligned domain, periodic y and z, and an independent
linearized constant-density acceleration reference. The earlier failed
pressure-ended and periodic-wall benchmarks remain unchanged.

Use a 0.016 m long domain with 64 interior x cells, spacing 0.00025 m,
4-by-4 periodic transverse cells, density 1060 kg/m³, viscosity 0.004 Pa s,
cap pressures +0.8/-0.8 Pa, and duration 0.2 s. Pressure ghosts lie half a
grid spacing beyond each end, so use the existing fractional pressure mode
with fraction 0.5. Initialize all populations with the corresponding linear
pressure and zero velocity. Run 363, 726, and 1452 steps on CPU and hardware
Vulkan with legacy collision, exactly as in the matched aligned comparison;
the boundary topology, wall absence and initial seed differ from that case.
Track mass exchange including collision drift. Both timesteps and relaxation
change together.

The linearized reference is `p(x)=100*(0.008-x) Pa` and spatially uniform
`u_x(t)=100*t/1060 m/s` with no transverse velocity. It satisfies the
linearized continuity and momentum equations and imposed end pressures, but
not the full weakly compressible nonlinear equations exactly. At 1x the
reference endpoint Mach number is about 0.072, so this is a bounded diagnostic,
not a proof of continuum accuracy or exact transient order.

Before observing results require each backend and timestep, on the central
half of original interior cells: velocity L2 error <=5% of the reference,
pressure L2 error <=10% of the reference, transverse velocity L2 <=1% of the
reference velocity norm, and each cap's final outward-flow error <=5% of the
linearized reference. Require Mach <=0.15 and storage-aware relative mass
residual <=1e-8. Require successive same-grid velocity differences <=2% and
the latter no larger than the former. Require CPU/Vulkan population <=2e-7,
velocity <=1e-4 m/s, pressure <=0.001 Pa and per-step port/collision ledger
<=1e-11 kg. A failed check remains failed.

Independently reconstruct the mask, periodic sources, node mapping, initial
population, first fractional f64 step, selected mass ledger and final fields.
Check the reference directly against the linearized differential equations
and its pressure/flow boundary values. Preserve raw outputs, exact binary,
source and hash records, resource use and any failures. Limit each process to
180 s and 2 GiB RSS, GPU buffers to 128 MiB with at least 1 GiB headroom,
files to 100 MiB, total output to 1 GiB and campaign time to 1800 s. No
anatomical or clinical simulation follows.
