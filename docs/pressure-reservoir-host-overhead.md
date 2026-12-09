# Pressure-reservoir coupling host overhead

The [predeclared experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-host-overhead-plan.md) reduces
host work in the existing aligned-channel coupling without changing either of
its two GPU channel trials per step. Pressure roundtrip checking now evaluates
only the two pressure planes instead of materializing the whole field. The GPU
host path combines population validation, interior mass accumulation and peak
speed calculations into fewer passes while retaining f64 mass summation in the
same cell order. Full population readback and validation, both probe and final
acceptance checks, collision budgets, rollback and cancellation remain in place.

The frozen and new executable were run twice each in alternating order against
the same saved 12³/123 and 24³/492 reversed-flow inputs. All 16 processes
reproduced their corresponding previously frozen CPU or Vulkan step histories,
initial and final population hashes, and collision-source ledgers exactly.
Each process satisfied the predeclared resource checks. The
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-host-overhead-audit.json)
checks the saved reports and hashes against the prior campaign, source and
binary snapshots, resource records and timings.

| Case and backend | Frozen median wall | Candidate median wall | Candidate / frozen |
| --- | ---: | ---: | ---: |
| 12³ CPU | 0.219 s | 0.204 s | 0.930 |
| 12³ Vulkan | 0.446 s | 0.390 s | 0.874 |
| 24³ CPU | 4.905 s | 4.420 s | 0.901 |
| 24³ Vulkan | 6.803 s | 5.191 s | 0.763 |

These are complete process wall times on the recorded AMD Radeon RX 6600 XT
and CPU, with only two measurements per version; they are useful local evidence,
not a general performance estimate. Vulkan remains slower than CPU on both
cases. In the 24³ Vulkan runs, the median interval labeled readback fell from
3.070 s to 2.089 s. That interval includes CPU decoding and validation, so
this change cannot be attributed solely to transfer or mapping. The median
device timestamp remained about 0.132 s. Maximum allocated GPU buffers were
3,158,904 bytes per trial; sampled device-wide VRAM peaked at 767,229,952
bytes of 8,573,157,376, and the process RSS peak reported for these runs was
52,700 KiB. The complete campaign took 57.91 s including its release build.

A new nonuniform-state test compares the plane-only result exactly to the
original full-field calculation, and a separate test compares fused GPU host
validation against the original mass and peak calculations. Channel and
coupling tests, hardware Vulkan split/rollback and rejection tests, and strict
Clippy on both affected crates passed on Rust 1.88 and 1.99. Formatting and
workspace checks passed on Rust 1.99, as recorded in the
[build evidence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-host-overhead-build.json).
The [campaign summary](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-host-overhead.json) records
all measurements, source and binary hashes. Full reports, fields, logs and
executables are local in `data/direct-flow-validation/pressure-reservoir-host-overhead-v1`.

The change does not keep the channel device-resident, remove the two trials,
or establish anatomical, general 3D coupling or clinical validity. The original
Beltrami and legacy coupling failures remain unresolved.
