# Voxel collision mass diagnostic and opt-in correction

The failed half-time-step channel was reproduced on CPU one step at a time;
its final populations matched the frozen monolithic trial bit for bit. The
[independent mass ledger](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-barrier-mass-audit.json) attributes
`0.0721232915` lattice-mass units to collision and about `4.25e-10` to
streaming, reconciling with the observed `0.0721232920` total. The sum of the
absolute per-step streaming residuals was about `5.01e-9`. Five snapshots
were independently checked across all populations and directions; a separate
f64 collision calculation differed by at most `1.39e-11` per population.
This identifies the collision update as the source of the net drift in that
CPU case; it does not isolate a single floating-point term or prove the cause
in every flow. The [diagnostic plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/voxel-barrier-mass-diagnostic-plan.md)
and [run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-barrier-mass-ledger.json) retain the fixed
ledger, limits, source and artifact hashes.

`VoxelState` now offers an explicit `CollisionMode::RestMassCorrection` on CPU
and Vulkan. It uses a compensated sum of f32 collision increments to correct
the rest population. Legacy remains the default. Mode selection does not alter
stored populations; it survives trial and commit, while restoration from raw
shifted populations starts in legacy mode and requires explicit reselection.
The correction can leave a rounding residual and is not a general conservation
proof. Separate Vulkan shader paths preserve the prior legacy computation;
constructing the GPU adapter now creates both pipelines.

## Matched follow-up

The [fixed follow-up plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/voxel-barrier-rest-correction-plan.md) repeats the
four previously observed channel configurations with both modes on CPU and
hardware Vulkan and adds an N=8 reverse-force holdout. The corrected cases
pass the specified mass, commit, analytical, spatial-refinement, timestep,
wall-transfer, symmetry and CPU/Vulkan gates. The original legacy half-step
failure is unchanged.

| N=16 half-time-step case | Legacy relative mass drift | Corrected relative mass drift | Corrected commit |
| --- | ---: | ---: | --- |
| CPU | `1.40866e-4` | `9.59e-14` | Passed |
| Vulkan | `1.40865e-4` | `3.78e-13` | Passed |

These are net endpoint differences on one synthetic family, not a guarantee
of per-step conservation. In the corrected CPU full-step spatial sequence,
velocity errors at N=4, 8 and 16 were 2.392%, 0.599% and 0.148%; the fine
flow error was 0.357%. The half-step corrected-versus-legacy velocity change
was `4.55e-5` of the analytical norm on CPU and `6.73e-6` on Vulkan. The N=8
reverse-force corrected CPU case had 0.599% velocity and 1.438% flow error;
its Vulkan counterpart passed the same fixed checks. Across all paired cases,
CPU/Vulkan velocity differences were at most `2.43e-5` of the analytical
norm and centered-population differences at most `3.57e-10`.

All 32 frozen legacy input, barrier, output-population and field arrays from
the eight prior CPU/Vulkan cases replayed bit for bit. An initial follow-up
with a shared Vulkan shader produced small legacy bit-level differences; the
separate legacy shader restored exact replay. The first attempt and its
artifacts remain preserved. After a test-only lint correction, all 80 input,
barrier, output and field arrays across 20 cases matched the preceding
campaign bit for bit.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-barrier-rest-correction-audit.json)
reconstructs all fields and the fixed gates, including the reverse-force case;
separate tests reject corrupted saved fields and barrier flags. An independent
one-step f64 collision comparison for zero and nonzero force differs from CPU
by at most `4.94e-11` per population, and hardware Vulkan one-step, split-trial,
cancellation and state-preservation checks pass. Focused Rust 1.88 and 1.95
tests and strict solver Clippy pass; the Rust 1.88 workspace check passes.

The [campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-barrier-rest-correction-results.json)
contains the run limits, hashes and resource measurements. On the AMD Radeon
RX 6600 XT, the corrected half-step run used 121,912 bytes of explicit GPU
buffers and about 0.078 s of device time for 6,144 steps; the CPU trial took
about 0.263 s on this run. These small-case timings are not a general speedup
claim. Exact binaries, arrays, failed attempts, audit sources and logs remain
under `data/direct-flow-validation/voxel-barrier-*`; they are local and
Git-ignored. Source hashes cover selected files, not the full dependency closure.

The original [channel benchmark](voxel-barrier-channel.md) remains failed under
its original legacy conditions. This correction is opt-in research behavior;
it does not validate arbitrary cut-cell walls, anatomical ports, source units,
general 3D pressure, FSI, or clinical use. The earlier pressure-refinement
failure and coronary-case geometry/periodicity gaps remain open.
