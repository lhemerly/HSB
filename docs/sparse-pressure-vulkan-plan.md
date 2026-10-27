# Compact pressure-node Vulkan backend: fixed plan

Implement an explicit hardware-Vulkan trial backend for the existing compact
pressure-node state. It must use the same per-step port schedules, compact
pull-source topology, node-to-interior reconstruction, pressure scale,
collision modes, work and input limits, committed-state semantics, signed port
transfers and storage-aware mass-ledger acceptance. Use separate interior,
boundary, transfer and clock passes. Record f32 per-interior-cell collision
changes and per-link signed transfers for each step, and accumulate them in
f64 on the host. Reuse a bounded ledger buffer per chunk of at most 64 steps.
Check device status, chunk progress and cancellation between submissions;
cancellation cannot preempt a submitted chunk. Reject concurrent use, device
loss and unsupported GPU work before mutating committed state. Require hardware
Vulkan, no software fallback, and cap all explicit device buffers at 128 MiB.
Do not claim arbitrary anatomical port accuracy, moving-wall coupling or power.

Before archived cases, run synthetic tests against the compact CPU and existing
aligned pressure-channel implementations for nonuniform populations, reversing
and unequal pressure schedules, both collision modes, an irregular three-port
mask, split trials and both signs of transfer. Check one and multi-step
populations within 2e-7 absolute, velocity within 1e-4 m/s, pressure within
0.001 Pa and each per-port/step mass transfer or collision difference within
1e-11 kg. Require Mach <=0.15 and storage-aware residual <=1e-8 of initial
interior mass. Exact GPU split-state agreement is required where the same
per-step schedule and settings are used. Test missing/invalid schedules,
non-advancing time, resource rejection, cancellation after one submitted chunk,
concurrent use, device destruction and preservation of the committed state.
An independent f64 one-step implementation must check the nonuniform three-port
and aligned fixtures to 2e-7 per population, and reconstruct per-port transfer
and collision terms from saved states.

Replay the exact archived steady 8³/91, 16³/363, 32³/1450 and pulsatile
16³/363/182 cases with the previously verified compact CPU pressure-node path.
Require initial/schedule identity and fixed CPU/Vulkan parity gates above on
final populations/fields, per-step transfer and collision exchanges, split
state equivalence, Mach and storage-aware residual. Verify every comparison
from saved arrays and archived schedules, with independent link-ledger checks
at selected steps. These cases are already observed and not independent
anatomical validation; preserve any failures, timings and thresholds unchanged.

Record binary, source and input/output hashes, actual GPU identity, timestamps
if available, explicit device-buffer totals, CPU wall and user/system time,
process peak RSS and sampled device-wide VRAM. Per process <=180 s, <=2 GiB
RSS, >=1 GiB device-wide VRAM headroom, <=100 MiB/file, <=1 GiB output and
<=1800 s campaign. Device-wide sampling may miss transient peaks or include
other processes. No GPU cardiac-cycle speed, 85 ms endpoint, patient or
clinical claim and no upload are implied.
