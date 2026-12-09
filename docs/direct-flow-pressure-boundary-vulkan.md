# Vulkan pressure-plane channel experiment

The aligned pressure-plane channel now has a separate hardware Vulkan research
runner. Each time step dispatches an interior stream/collision pass followed by
a boundary reconstruction pass; both use the same f32 lattice constants,
boundary pressures, wall precedence and initial populations as the archived CPU
experiment. Per-workgroup records retain each step's oriented link transfers and
interior collision mass change for f64 host accumulation. This is not yet a
reusable anatomical port, circulation coupling interface or clinical solver.

The [fixed parity plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-pressure-boundary-vulkan-plan.md) passed on
the AMD Radeon RX 6600 XT with Mesa RADV Vulkan. GPU velocity and pressure
relative L2 errors were:

| Grid | Velocity error | Pressure error |
| ---: | ---: | ---: |
| 8³ | 2.740% | 9.892% |
| 16³ | 0.688% | 2.157% |
| 32³ | 0.173% | 0.528% |

All five cases passed the fixed refinement, flow, time/relaxation sensitivity,
Mach and storage-aware mass-ledger checks. The largest GPU ledger residual was
6.51e-9 of initial interior mass, below the fixed 1e-8 limit. The largest
CPU/GPU velocity difference was 0.00117% of the analytical velocity norm;
the largest pressure difference was 0.00755% of the analytical pressure norm.
These are comparisons on the same already-observed CPU cases, not independent
anatomical validation.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-pressure-boundary-vulkan-audit.json)
reconstructed the preflight, final fields, pressure, link ledgers and CPU/GPU
comparisons from saved arrays. The maximum one-step population difference from
the independent f64 calculation was 1.02e-9. The
[campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-pressure-boundary-vulkan.json) and
[build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-pressure-boundary-vulkan-build.json) bind
the sources and binary. CPU and GPU-feature tests and focused GPU Clippy passed
on Rust 1.88 and 1.99; the hardware preflight arrays and ledger replayed exactly.
The default test suites' hardware-only tests remain ignored; the campaign and
preflight replay themselves used the identified hardware Vulkan device.

For the 32³ case, one GPU process took 0.246 s end to end, including 0.153 s
solve time; its hardware timestamp covered 0.113 s and explicitly allocated
buffers totaled 31,228,688 bytes. The earlier four-thread CPU process took
4.19 s. These are individual local observations, not a general speedup claim;
device-wide VRAM samples include other workloads.

The first two preflight attempts stopped before simulation due to a WGSL
reserved name and initially obscured validation error. Both are preserved in
`data/direct-flow-validation/pressure-boundary-vulkan-v1` and `-v2`; the
corrected campaign is `-v3`. The first two build-check attempts stopped at the
free-space guard; after clearing rebuildable workspace Cargo artifacts, the
third passed. No numerical gates were changed.

The result covers one aligned, fully developed synthetic channel. A later
[pulsatile and reverse-flow test](direct-flow-pulsatile-pressure.md) exercises
the same aligned boundary under a time-varying prescribed pressure. Oblique or
anatomical boundaries, general pressure accuracy,
0D/1D exchange, FSI and clinical validity remain unverified. The original
Beltrami pressure-refinement failure remains failed. New artifacts remain
local after the earlier private GitHub checkpoint.
