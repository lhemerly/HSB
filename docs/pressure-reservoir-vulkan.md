# Experimental hardware Vulkan reservoir coupling

The aligned pressure-channel/two-vascular-reservoir component now offers an
explicit hardware Vulkan trial under the opt-in `pressure-channel-gpu` feature.
Callers construct `PressureChannelGpu::new_vulkan()` and pass it to
`CoupledState::trial_vulkan` or `trial_vulkan_with_progress`; no CPU or software
fallback is selected. CPU and Vulkan share the same one-lattice-step staggered
transaction, interface checks, collision-source budget, checkpoint and rollback
rules. Backend failures retain the channel failure detail when available;
failed or cancelled trials return no committable partial state.

The [predeclared experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-vulkan-plan.md) compares live
CPU and Vulkan runs on the frozen symmetric 8³/91 and reversed-flow asymmetric
12³/123 synthetic cases. The CPU fields and per-step histories reproduce the
frozen CPU cases exactly. Both GPU cases pass the fixed per-step pressure,
probe, Mach, collision-adjusted mass and source-budget checks, and their
four-phase and final-field differences are below the fixed 1% parity limits.

| Case | Maximum phase pressure difference | Maximum phase flow difference | Final velocity L2 difference |
| --- | ---: | ---: | ---: |
| Symmetric 8³ | 6.44e-8 | 9.92e-7 | 9.18e-7 |
| Reversed 12³ | 2.81e-9 | 2.62e-7 | 3.01e-7 |

Pressure differences are normalized by initial pressure difference, flow by
peak reference phase flow, and velocity L2 by the matched CPU velocity norm.
The largest absolute per-step aggregate collision-source sum was `8.71e-10`
of initial channel mass, below the explicit `1e-8` budget. This source budget
still permits cancellation between cells within a step.

The GPU was an AMD Radeon RX 6600 XT using RADV/Mesa 26.2.3. Measured end-to-end
process wall times were 0.083 s CPU versus 0.256 s Vulkan for the 8³ case, and
0.224 s CPU versus 0.451 s Vulkan for the 12³ case. These small-case runs do
not establish GPU speedup. Each lattice step performs **two separate GPU
channel trials** with host/device setup and readback. The GPU reports 182 and
246 channel trials, respectively; its aggregated device timestamp times were
0.0132 s and 0.0183 s, while setup, host submission/wait, transfers and readback
also contribute to wall time. Maximum allocated GPU buffers per channel trial
were 117,112 and 394,968 bytes; sampled device-wide VRAM and host RSS are in
the [campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-vulkan.json). The 14.53 s
campaign time includes the release build.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-vulkan-audit.json)
reconstructs field masses, reservoir pressures, signed transfers,
collision-adjusted ledgers and the source budgets, recomputes CPU/GPU parity,
and independently evaluates the frozen finite-mode references. Maximum
reference pressure and flow disagreements with that matrix evaluation were
`1.85e-12` and `2.07e-12` normalized. The audit checks exact source and binary
hashes and the [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-vulkan-build.json).
Tests pass on Rust 1.88 and 1.99, including hardware Vulkan split/rollback,
cancellation, rejection, budget and checkpoint cases. A simulated backend
failure verifies propagation of cell and GPU-status details; it is not a
hardware device-loss experiment. Strict Clippy, workspace and default
normal-dependency checks pass on both supported toolchains where applicable.

The raw fields, histories, resource logs and source snapshots are in
`data/direct-flow-validation/pressure-reservoir-vulkan-v1`. This is an opt-in,
small aligned-channel research path, not persistent device-resident coupling,
general 3D/0D/1D integration, anatomical or clinical validation. Broader GPU
geometry, timestep/refinement and failure coverage remain open; the original
legacy coupling and Beltrami pressure-refinement failures remain preserved.
All new work is local.
