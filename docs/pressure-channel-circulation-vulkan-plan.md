# Hardware Vulkan three-domain coupling follow-up

Freeze before implementation or measurement. Extend the experimental
channel/0D/1D transaction with an explicit hardware Vulkan channel backend,
while keeping the 1D/circuit stages, shared mass transfers, pressure checks,
source budget, step limits, progress cancellation and commit/rollback semantics
identical to CPU. GPU errors must propagate without CPU or software fallback.
Each lattice step still performs two full channel trials; no device-resident or
real-time performance is assumed. Checkpoint format remains backend-neutral.

Replay the frozen 24³/492-step reversed-flow initial channel at the same
`0.000025 s` maximum 1D/circuit step, with 128 and 512 vessel cells from the
previous trace study. CPU runs must match the corresponding saved complete
histories and final fields exactly. For each backend and case require all
previous per-step positive volume, Mach, pressure roundtrip, probe, channel and
closed-system mass, collision budget and linear-reference accuracy checks.
Require the CPU and Vulkan 1D substep durations to match bit-for-bit for every
lattice step, with ten accepted attempts as before. Use explicit Vulkan hardware
identity and require 984 channel trials per run.

At the four frozen phases require CPU/Vulkan maximum differences <=0.01 using
0.483 Pa for both reservoir pressures and their difference and `1e-7 m³/s`
for both channel flows and both 1D outward port flows. Require final channel
pressure max error <=0.01 under that pressure scale, final velocity relative
L2 difference <=0.01, final vessel area maximum difference divided by `9e-6 m²`
<=0.01 and final vessel-flow maximum difference divided by `1e-7 m³/s` <=0.01.
Both backends must individually stay <=0.05 against the previously audited
linear reference. Report the absolute/net collision ledgers separately and
benchmark full wall, setup, GPU trials, readback, device time, RSS and VRAM.
Do not retrofit thresholds or claim clinical or general-geometry acceptance.

Test CPU/Vulkan parity, hardware split and restart, staged-state rejection,
rollback on cancellation, work and collision budgets, input/acceptance errors,
and preservation of backend failure details. Independently audit field mass,
1D storage, pressure laws, port resistance, source, all phase and final-field
parity, frozen CPU replay and resource limits, distinguishing audit integrity
from scientific pass/fail. Preserve original strict orientation, 16-to-128
vessel sensitivity, reference and Beltrami failures. Require tests and strict
Clippy on Rust 1.88 and 1.99. Per-process limits: 120 s, 2 GiB RSS, 128 MiB
GPU buffers, and at least 1 GiB observed free VRAM, with active cancellation if
headroom falls below this; campaign <=1800 s and <=1 GiB output.
