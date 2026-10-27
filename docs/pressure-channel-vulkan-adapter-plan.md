# Reusable pressure-channel Vulkan adapter plan

Fix this plan before implementation. Extend the existing rectangular aligned
pressure-channel state and trial contract to an explicit hardware Vulkan
backend. Use the already tested centered D3Q19 interior and two-stage pressure
plane algorithm, generalized to distinct x, y and z sizes and independent
inlet/outlet end-of-step gauge pressure samples. The geometry, units, mass
ledger and numerical validity domain remain those of the CPU adapter. This is
not arbitrary anatomy, 0D/1D coupling, FSI, or clinical acceptance.

Require the same immutable committed state, pressure-target validation,
representable physical time, work limits, explicit commit and outward-positive
per-step SI exchanges as the CPU component. Use separate GPU passes for
interior, boundary and clock. Retain per-step, per-workgroup f32 link-transfer
and collision records and accumulate them in f64 on the host; include their
buffer size in a 128 MiB explicit GPU allocation cap before allocating.
Submit at most 64 steps per chunk, check GPU diagnostics and device loss after
each chunk, and check cancellation between chunks. A failed GPU trial returns
the number of fully completed chunks' steps and optional diagnostic flags,
without altering the committed state. Cancellation callbacks are observations;
submitted work is not preempted. Reject concurrent use of one GPU adapter and
do not fall back silently to CPU or software Vulkan. Return measured setup,
solve, readback, timestamp if available, buffer allocation and chunk count.

Replay the archived nonuniform preflight, three steady channel cases and 20
pulsatile snapshots. Require exact initial input and schedules; compare GPU
fields with the already audited GPU examples and CPU adapter using the
predeclared pressure-channel Vulkan parity tolerances: velocity <=0.005 of the
corresponding analytical scale and maximum component <=1e-4 m/s, pressure
<=0.01 of its scale, and each final nominal boundary flow <=0.005 of reference
flow scale. Require finite positive states, Mach <=0.15 and storage-aware mass
ledger <=1e-8 of initial interior mass. Independently check each per-step
ledger, pressure targets and final fields from saved arrays. One-step
populations must agree with independent f64 reconstruction within 2e-7 and link
and collision terms within 1e-5 lattice-mass units.

Additionally exercise a non-cubic 8×6×5 channel with unequal inlet/outlet
pressures and nonuniform initial density/velocity. Check every one-step
population against independent f64 arithmetic <=2e-7; compare a 70-step CPU
and hardware GPU run with maximum velocity component difference <=1e-4 m/s,
maximum pressure difference <=0.001 Pa and total outward mass-transfer and
collision differences <=1e-11 kg. Check exact schedule/initial identity,
valid states, pressure-plane target accuracy, mass ledger and split-step
behavior. Test invalid schedules, bounds and non-advancing time, cancellation
after a completed chunk, rejected commit, simultaneous-use rejection and
device destruction before submission and after a completed chunk. Retain
original committed-state bytes through each failure. Hardware tests must be
run explicitly on an actual Vulkan device.

Record exact source, binary, inputs and outputs, hardware and driver, wall and
timestamp measurements, peak host memory, sampled device-wide VRAM and failed
attempts. Require each process <=120 s, 2 GiB host RSS, >=1 GiB device-wide
headroom, total <=1800 s and output <=1 GiB. Do not change fixed gates after
results or reclassify the earlier failed Beltrami pressure-refinement gate.
No upload, patient data, or clinical claim.
