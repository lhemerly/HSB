# Matched pressure-channel wall control

Compare a wall-free channel against one bounded by halfway no-slip walls,
with the same 64 x 16 x 4 interior cells, physical dimensions, cap positions,
fractional cap value 0.5, initial linear pressure, fluid properties, duration
and pressure schedule. The wall-free version is periodic in y and z; the
bounded version uses two solid y collars and periodic z. Pressure nodes cover
all 16 x 4 transverse face samples. Corner links in the wall case interact
with bounceback and are not independent of the end treatment. Thus this is a
matched comparison of wall topology, not proof of a unique defect. Use the
same 363, 726 and 1452 steps, legacy collision, CPU and hardware Vulkan.

Use the linearized uniform-acceleration reference for the periodic channel,
and the independent transient planar Poiseuille series for the wall case.
They solve different boundary-value problems; their normalized errors and
sensitivity should not be subtracted as equivalent physical quantities.
Neither reference exactly captures nonlinear weakly compressible flow.

Before observing results, for each run require central-half velocity error
<=5%, pressure error <=10%, both port-flow errors <=5%, transverse velocity
<=1%, Mach <=0.15 and relative mass-ledger residual <=1e-8. For each
geometry/backend require successive central velocity differences <=2% of
the appropriate analytic norm, with the latter no larger than the former.
Require CPU/Vulkan population <=2e-7, velocity <=1e-4 m/s, pressure <=0.001
Pa and per-step port/collision ledger <=1e-11 kg. A failed result is retained.

Independently reconstruct both masks, all pressure nodes, periodic/bounceback
sources, initialization, fractional f64 first step, selected transfer ledger,
final fields and analytic references; verify the previous plug-control
archive hashes. Retain raw data, inputs, scripts, exact binary and resources.
Limits: <=180 s and 2 GiB RSS per process, <=128 MiB GPU buffers, >=1 GiB
GPU headroom, <=100 MiB/file, <=1 GiB output and <=1800 s campaign. No
anatomical or clinical result follows.
