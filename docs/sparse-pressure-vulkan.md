# Compact pressure-node Vulkan backend

`voxel::sparse::pressure::gpu::PressureGpu` advances the existing compact
pressure-node state on a hardware Vulkan device. It uses the same end-of-step
named-port pressure schedule, pull-source map, boundary reconstruction and
storage-aware acceptance contract as the CPU mode. Separate GPU passes update
interior populations, record link transfers, reconstruct pressure nodes and
advance the schedule clock. The backend does not map anatomical openings or
support moving walls or interface power.

Each chunk holds at most 64 steps. Its ledger records per-interior-cell f32
collision changes and per-link f32 signed transfers; the host accumulates those
values in f64 for each port and step. Chunk capacity can be reduced to respect
the 128 MiB explicit GPU-buffer limit; oversized cases are rejected. GPU work
is checked between chunks. Cancellation can wait for an already submitted
chunk, and failed, cancelled or rejected trials do not mutate the committed
state. One adapter rejects simultaneous use and requires hardware Vulkan.

The [fixed plan](sparse-pressure-vulkan-plan.md) compared synthetic aligned
channels and an irregular three-port mask with the compact CPU path, including
unequal and reversing pressures, nonuniform populations, both collision modes,
split trials and a run longer than one chunk. The declared population,
velocity, pressure, per-port transfer, collision, Mach and storage-aware mass
checks passed. An independent f64 one-step calculation on the nonuniform
three-port and aligned fixtures had maximum population discrepancy below
`8.29e-10`. Hardware tests also covered invalid schedules, rejected commits,
resource-limit and concurrent-use rejection, cancellation after a chunk, and
device destruction. Those tests do not establish recovery from every possible
driver failure or accuracy on arbitrary anatomical boundaries.

The four previously observed steady and pulsatile aligned-channel cases were
replayed on Vulkan against the compact CPU pressure implementation. Across
them, the maximum CPU/Vulkan final differences were `5.34e-8` per population,
`2.77e-7 m/s` per velocity component and `8.02e-6 Pa` in pressure. The largest
per-step port or collision difference was `5.77e-13 kg`; the largest reported
full-trial relative mass-ledger residual was `1.51e-9`. All GPU 3+remainder
splits reproduced the corresponding full-trial populations bit for bit.

The [independent audit](evidence/sparse-pressure-vulkan-audit.json) rebuilt
the small three-port topology, mask and initial state, checked one-step results
against a separate f64 calculation, reconstructed port and collision transfers,
and recomputed the CPU/Vulkan gates for all four archived runs. It checked
before/after states and link ledgers at three selected steps per archive; those
samples are not an independent reconstruction of every GPU time step. The
underlying [steady](direct-flow-pressure-boundary.md) and
[pulsatile](direct-flow-pulsatile-pressure.md) analytical evidence applies to
the original aligned geometry only.

On the recorded AMD Radeon RX 6600 XT with Mesa RADV 26.2.3, the 32³,
1,450-step full GPU trial took 0.584 s including setup, solve, readback and
trial validation; its device timestamp was 0.310 s. It allocated 32,205,456
bytes of explicit GPU buffers in 23 chunks. The complete process, which also
ran the split and selected-step replays and wrote outputs, took 1.89 s and
peaked at 78,884 KiB RSS. Peak sampled device-wide VRAM was 851,611,648 of
8,573,157,376 bytes. Samples can include other workloads and miss brief peaks.
These single-run measurements do not establish an 85 ms end-to-end cardiac
simulation or a controlled speed comparison with the CPU replay.

The [run record](evidence/sparse-pressure-vulkan-run.json),
[case reports](evidence/sparse-pressure-vulkan-reports.json) and
[audit](evidence/sparse-pressure-vulkan-audit.json) retain inputs, per-step
exchanges, limits, timings and selected source and output hashes. Complete
populations, selected snapshots, binaries and logs remain local in
`data/direct-flow-validation/sparse-pressure-vulkan-v2` and
`sparse-pressure-vulkan-audit-v2`; selected source hashes do not cover the
full dependency closure. Two early shader preflights failed at parsing reserved
identifiers before dispatch; the [attempt record](evidence/sparse-pressure-vulkan-early-attempts.json)
notes that their original shader files and standalone logs were not saved.
The v1 campaign is retained; v2 followed an adaptive-chunk hardware test,
and all 56 saved numerical arrays matched v1 bit for bit. The final hardware
tests and strict GPU-feature Clippy pass on Rust 1.88 and 1.95; the prior CPU pressure tests and workspace check pass.

Reproduce after restoring the exact archived aligned-channel cases and compact
CPU audit. The runner uses the recorded hardware/sysfs interface and refuses
to overwrite its fixed output directory:

```sh
cargo +1.88.0 build --release -p hemo-solver-3d --features gpu --example sparse_pressure_gpu_replay --example sparse_pressure_gpu_preflight --locked --offline
python scripts/run_sparse_pressure_vulkan.py
OPENBLAS_NUM_THREADS=1 timeout 180s python scripts/audit_sparse_pressure_vulkan.py
cargo +1.88.0 test -p hemo-solver-3d --features gpu --test sparse_pressure_gpu --locked --offline -- --ignored
```

Source-face-to-node anatomical mapping, adequate sampling of small openings,
independent anatomical flow validation, circulation coupling, moving walls and
clinical use remain open. The original Beltrami pressure-refinement failure is
unchanged. This work and its raw evidence remain local and have not been added
to the earlier private GitHub checkpoint.
