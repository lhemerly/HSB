# Reusable pressure-channel Vulkan component

`pressure_channel::gpu::PressureChannelGpu` runs the same aligned rectangular
pressure-channel state and end-of-step inlet/outlet pressure schedule on a
hardware Vulkan device. A GPU trial owns separate buffers and returns the same
outward-positive SI exchanges, storage-aware mass diagnostics and explicit
commit interface as the CPU component. It accepts independently specified
pressure values at the two planes; the axes, gauge, walls and restrictions are
described in the [CPU component contract](pressure-channel-adapter.md).

The GPU uses separate interior, boundary and clock passes. It records link
transfers and collision mass changes per workgroup and step, then accumulates
them in f64 on the host. Explicit buffers are capped at 128 MiB. Trials submit
at most 64 steps per chunk and check diagnostics and device status between
chunks. Cancellation cannot preempt a submitted chunk; failures report the
last fully completed chunk, with GPU status flags when available. A single GPU
adapter rejects concurrent use, and hardware Vulkan is required. A failed,
cancelled or rejected trial leaves its borrowed committed state unchanged.

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-vulkan-adapter-plan.md) replayed the archived
nonuniform preflight, three steady cases and 20 pulsatile snapshots against the
CPU component and earlier GPU examples. All declared parity, pressure,
velocity, signed-flow, positivity, Mach and mass-ledger checks passed. The
largest relative interior mass-ledger residual was 6.51e-9. The new 8×6×5
non-cubic case used nonuniform initial fields and unequal pressure schedules;
its maximum 70-step CPU/GPU velocity difference was 2.18e-10 m/s, pressure
difference 1.39e-8 Pa, and total exchange difference 8.63e-14 kg. Its one-step
GPU populations differed from an independently reconstructed f64 update by at
most 5.50e-9.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-gpu-audit.json) recomputed the
saved fields, schedules and exchange ledgers. The
[campaign](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-gpu-adapter.json) and
[build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-gpu-build.json) bind the inputs,
source, binaries and results. Rust 1.88 and 1.99 CPU and GPU-feature tests and
focused Clippy passed. Explicit hardware tests on both toolchains exercised
cancellation after a chunk, resource limits, non-advancing time, rejected
commit, simultaneous use, and device destruction before and during a trial.
Those checks do not prove recovery from every possible driver failure.

On the recorded AMD Radeon RX 6600 XT with Mesa RADV, one full-duration 32³
pulsatile process took 0.403 s end to end, including 0.197 s solve time and
0.131 s GPU timestamp; it allocated 31,240,320 bytes of explicit buffers.
These are single local observations, not a general speedup guarantee.
Device-wide VRAM samples include other workloads. A Rust 1.99 lint found during
development was fixed before the final replay and build checks.

This component remains a fixed rectangular research channel. Oblique or
anatomical boundaries, general 3D pressure accuracy, circulation coupling,
interface power, FSI and clinical validity remain unverified. The original
Beltrami pressure-refinement gate remains failed. Raw evidence is local under
`data/direct-flow-validation/pressure-channel-gpu-adapter-v3`, after the earlier
private GitHub checkpoint.
