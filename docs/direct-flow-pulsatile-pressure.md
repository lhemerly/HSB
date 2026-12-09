# Pulsatile pressure-plane channel experiment

Separate CPU and hardware Vulkan research runners now apply a time-varying
pressure difference across the aligned channel. The imposed gradient is
`−100 cos(2πt/0.16) Pa/m`; the initial velocity is zero and the initial
pressure is linear. The GPU advances its time index in a separate pass after
the boundary update, so all boundary nodes use the same pressure sample.
This tests a prescribed boundary, not a coupled circulation interface.

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-pulsatile-pressure-plan.md) compared four phases
over 0.2 s with a zero-start analytical solution of the unsteady planar Stokes
equation. Flow through both measured link planes had the expected forward and
reverse signs at the declared phases. Maximum errors over the four phases,
normalized by the largest corresponding analytical norm across those phases,
were:

| Grid | CPU velocity | Vulkan velocity | CPU pressure | Vulkan pressure | Worst flow, either backend |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | 31.89% | 31.89% | 23.98% | 23.98% | 35.36% |
| 16³ | 8.71% | 8.71% | 6.70% | 6.70% | 10.19% |
| 32³ | 2.26% | 2.26% | 1.74% | 1.74% | 2.73% |

The fixed fine-grid, refinement, time/relaxation, reversal, CPU/GPU parity,
Mach and storage-aware mass checks passed. The coarse grid's substantial error
is retained; the accuracy bound applied to the finest grid. The largest mass
ledger residual was 3.98e-9 of initial interior mass. Across the 20 paired
snapshots, the largest CPU/GPU velocity and pressure differences were 0.000624%
and 0.00129% of their respective four-phase reference norms.

An [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-pulsatile-pressure-audit.json)
reconstructed the fields, pressure schedules, link ledgers, comparisons and
gates from saved arrays. It also compared the analytical reference to a
separate finite-difference Crank–Nicolson solution: the largest normalized
reference discrepancy was 0.00149%. The [campaign](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-pulsatile-pressure.json)
and [build checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-pulsatile-pressure-build.json) bind the
source, binary and outputs. CPU and GPU-feature tests and focused Clippy passed
on Rust 1.88 and 1.99, and both hardware and CPU preflight arrays replayed
exactly. Default hardware-only tests were ignored; the campaign and Vulkan
preflight replay used the recorded AMD Radeon RX 6600 XT.

For the full-duration 32³ case, one four-thread CPU process took 4.13 s and one
Vulkan process took 0.277 s; the latter reported 0.117 s of GPU timestamp and
31,234,488 bytes of explicit GPU buffers. These are single local observations,
not a general speedup claim. Device-wide VRAM sampling includes other workloads.

The first campaign completed all cases but failed an exact schedule check near
zero pressure because the Python check evaluated the same formula in a
different floating-point order. The largest discrepancy was 8.5e-18 in lattice
density; CPU and GPU schedule bytes already matched. The check was corrected
to reproduce the declared operation order and the campaign was rerun without
changing its numerical thresholds. The first independent-audit attempt failed
to serialize a NumPy boolean; the corrected audit was saved separately. The
failed attempts and rerun remain under `data/direct-flow-validation`.

This is a synthetic, aligned, fully developed channel and an incompressible
reference for a weakly compressible lattice scheme. It does not establish
anatomical boundaries, general pulsatile CFD, 0D/1D coupling, FSI or clinical
validity. The original Beltrami pressure-refinement failure remains failed.
The work is local after the earlier private GitHub checkpoint.

The same update is now available as a [reusable pressure-channel component](pressure-channel-adapter.md)
with explicit trial/commit and storage-aware exchange diagnostics, including a
separately validated [Vulkan backend](pressure-channel-vulkan-adapter.md).
