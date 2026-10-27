# Matched-length channel refinement with a 512-cell vessel

Freeze before implementation or measurement. Prior 3D/circuit/1D spatial
checks used a 16-cell vessel and changed physical channel length with grid
size. The 512-cell case was only run on a 24³ channel. Test joint channel
space/time refinement without changing the physical plane separation or the
vessel model.

Use the archived 24×24×24, 492-step reversed-flow state and its 512-cell
vessel/circuit configuration. For the new fine case use a 47×48×48 channel,
1968 steps and 512 vessel cells over 0.12 s. Set spacing `0.0036/48 m`; the
pressure planes are `46*h = 0.00345 m` apart, exactly the same physical length
as `(24-1)*(0.0036/24)`. Both have 0.0036 m wall-normal height and periodic
span. Generate the fine channel's zero-velocity, linear-pressure initial state
using the same initializer and physical pressure profile; require its maximum
initial pressure error <=1e-5 Pa and initial speed <=1e-12 m/s. Keep density,
viscosity, pressure reference, resistances, compliances, vessel and all other
physical parameters fixed. The lattice timestep is quartered when spacing is
halved, so relaxation stays approximately fixed while physical lattice sound
speed changes. This is a coupled space/time refinement, not a separate order
study. The finer grid is a new synthetic configuration, not patient data.

Run both grids on CPU and explicit hardware Vulkan. Reuse the audited linear
reference for length 0.00345 m: its 24/492 samples for the coarse case and
24/1968 samples for the fine case. Its use of the label `n=24` encodes the
physical length, not a requirement that the new simulation grid be 24 cells.
The reference is approximate and linearized. At each step require positive
finite volumes and populations, Mach <=0.15, pressure roundtrip <=1e-5 Pa,
probe transfer difference <=1e-13 kg, channel mass residual <=1e-8, total mass
residual <=1e-9 and aggregate absolute collision-source budget <=1e-8 of initial
channel mass. Require all phase pressure, both channel-port and both vessel-port
errors <=0.05 under the original 0.483 Pa and 1e-7 m³/s scales. For each
backend require the fine-grid maximum phase pressure error and maximum phase
channel-flow error each be strictly less than the corresponding coarse value;
report vessel errors without requiring them to decrease. Compare corresponding
phase pressure and vessel flows at common endpoints and both channel flows at
their declared, different interval midpoints. Report raw and reference-time-
corrected channel-flow changes; do not treat their magnitude as a pure spatial
change. Record reference error at each phase, not only its maximum.

Use maximum 1D/circuit substep 0.12/7872 s and require 7872 accepted steps in
each run, no retries, positive substep durations and per-duration differences
from the corresponding coarse schedule <=1e-15 s. The existing saved coarse
schedules differ at most 1.4e-17 s because of clock rounding, so cross-grid
bitwise identity is not assumed. CPU/Vulkan substeps at a given grid must match
bitwise. The 24-grid CPU and GPU must reproduce the corresponding previously
saved full trajectories and initial/final fields exactly. Fine CPU and GPU must
have identical initial fields. Require CPU/Vulkan maximum phase pressure and
both channel and 1D flows, final channel pressure max and velocity L2, final
1D area and flow differences <=0.01 using the original comparison scales.
Require explicit hardware GPU identity, two GPU channel trials per lattice
step, and all existing rollback/failure contracts unchanged.

Independently audit initial dimensions, physical length, pressure/velocity
profile, saved f32 fields and masses, circuit/vessel and total ledgers,
reference metrics, exact coarse replay, substep schedules, CPU/GPU parity,
refinement gates and retained earlier failures. Separate audit integrity from
scientific acceptance. Save all source, binaries, initial/final fields,
histories, seeds, failed runs and resource measurements. Per process: <=360 s,
2 GiB RSS, 128 MiB GPU buffers, and >=1 GiB sampled free VRAM, with active
cancellation if headroom or RSS fails. The extended time limit covers the
roughly eightfold larger fine grid; campaign <=1800 s, output <=1 GiB. Run
scoped tests, hardware regressions and strict Clippy on Rust 1.88 and 1.99.
This does not establish general geometry, independent nonlinear reference,
clinical, FSI, or resolution of the original Beltrami and vessel failures.
