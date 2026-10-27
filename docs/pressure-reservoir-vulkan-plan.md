# Opt-in Vulkan channel/reservoir coupling experiment

Predeclare this experiment before implementation. The existing CPU coupling is
a one-lattice-step staggered aligned-channel/two-reservoir method; the channel
component separately supports hardware Vulkan. Add an opt-in `pressure-channel-gpu`
feature and reuse the same coupling transaction and collision-source ledger
with explicit hardware Vulkan selection. No software fallback. Preserve the CPU
API, default dependency tree, limits, checkpoint and rollback contracts.

For each lattice step, run the same two channel trials with current and updated
reservoir pressures. Verify the probe/exchange difference and interface pressure,
channel and global collision-adjusted mass, collision-source budget and Mach
under the same limits as CPU. A GPU or numerical failure must discard the whole
coupled trial and retain last completed *uncommitted* diagnostics; expose backend
status/cell information when the channel supplies it. Cancellation is pure,
progress-aware and may occur inside a submitted channel step. Report actual
backend identity and separate setup, upload, solve and readback timings, buffer
allocation and end-to-end wall time. This deliberately performs two host/device
transactions per lattice step and is not a persistent-GPU implementation.

Use the frozen symmetric 8³/91 and reversed-flow asymmetric 12³/123 corrected
CPU cases, identical initial states, source budget 1e-8 and fixed parameters.
Compare live GPU coupling with matched CPU and the frozen references at the
same four phase samples. Require maximum pressure difference and either port
flow difference <=0.01 normalized by initial pressure difference and peak
reference flow; require maximum final interior velocity L2 relative difference
<=0.01 and pressure max <=0.01. Both backend simulations must satisfy original
per-step positivity, Mach, pressure roundtrip, probe, mass and source limits.
Record the full GPU per-step collision sums, not just an adjusted balance.
Test cloned/staged isolation, GPU split-versus-whole consistency, invalid limits,
source budget and cancellation at zero and after two completed steps, rejected
commit and checkpoint behavior. Keep all original failed cases and make no
anatomical, patient, clinical or general 3D/0D/1D claim.

Measure actual GPU identity, host RSS, source and binary hashes, CPU/GPU wall,
GPU device and host timing, peak allocation and sampled VRAM. Limit each process
to 120 s, 2 GiB, GPU buffers <=128 MiB, leave >=1 GiB device headroom, campaign
<=1800 s and output <=1 GiB. Independently audit saved fields, pressure/flow
and collision-adjusted ledgers, source budgets and references. If a gate fails,
keep it and do not relax thresholds or claim GPU parity.
