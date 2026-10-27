# Compact-fluid voxel Vulkan backend

`voxel::sparse::gpu::SparseVoxelGpu` advances the compact CPU state on a
hardware Vulkan device using the same precomputed pull-source indices. A trial
uses separate buffers, checks device and numerical status between chunks of at
most 64 steps, and returns a state that must pass the same explicit commit
limits. Cancellation cannot preempt a submitted chunk; cancellation, failure
or rejection does not alter the committed state. The adapter rejects concurrent
use, device loss and explicit buffer requirements above 128 MiB. It does not
fall back to software Vulkan and does not add open ports or moving walls.

The [fixed plan](sparse-voxel-vulkan-plan.md) compared hardware Vulkan with the
compact CPU and existing dense CPU/Vulkan paths on synthetic all-fluid and
irregular masks, including wrapped links, reciprocal internal barriers, forced
and unforced cases, both collision modes, and one- and seven-step runs. The
fixed population, SI velocity and pressure parity limits passed. Tests also
covered exact split trials, rejected commits, cancellation after a completed GPU
chunk, concurrent-use rejection, explicit buffer-limit rejection and device
destruction. Those device-loss tests do not prove recovery from every driver
failure. A separately implemented f64 one-step calculation on the fixed
nonuniform forced preflight agreed with CPU and Vulkan within `5.19e-11` per
population. These are software and numerical-method comparisons, not independent
anatomical CFD validation.

## Forced development-mask feasibility

Both backends advanced the previously audited 192³ coronary development mask
for eight steps from rest with the same prescribed constant acceleration of
`0.001 m/s²`. The mask has 197,376 fluid cells; the 59 detected fluid links that
hit the source boundary were blocked reciprocally. Both collision modes passed
the predeclared mass, Mach, parity and exact 3+5-step split checks. The largest
CPU/Vulkan differences across the two modes were `5.83e-10` per population,
`5.26e-11 m/s` per velocity component and `1.17e-9 Pa` in relative
lattice-pressure comparison. The CPU mean x velocity at the final step was
approximately `9.0e-5 m/s`; it reflects this artificial forcing, not a measured
coronary velocity. Maximum reported Mach was approximately 0.00352. The legacy
net mass drift was about `1.49e-7`; the corrected net drift was at most
`5.25e-13` in absolute value across these endpoints. These are short-run net
measurements, not guarantees of per-step conservation.

The [independent audit](evidence/sparse-voxel-vulkan-audit.json) rebuilt all
3,750,144 compact pull indices from the saved mask and barriers, checked the
barriers against the earlier independent source-link audit, reconstructed all
saved CPU and GPU fields, and recomputed the fixed comparisons. It verified
initial-state identity, finite values, resource checks and each backend's
bit-identical split output. The small fixture's mask, barriers and nonuniform
initial state were also reconstructed independently. Source triangle
intersections remain sampled rather than exhaustively verified.

The hardware was an AMD Radeon RX 6600 XT using Mesa RADV 26.2.3. For the
192³ eight-step trials, one legacy CPU trial took 0.095 s; its Vulkan trial took
0.057 s including upload, solve, readback and trial validation. The corrected
CPU and Vulkan trials took 0.108 s and 0.063 s. These are single observations,
not a performance distribution. Topology construction took about 0.063 s and
was separate from each trial; complete process times, including device setup,
repeated trials and saved outputs, were 0.43–0.51 s for the Vulkan cases.
The legacy and corrected eight-step GPU timestamps were 0.0089 and 0.0131 s,
respectively; each trial explicitly allocated 60,002,392 GPU-buffer bytes.
Peak sampled device-wide VRAM was 831,352,832 of 8,573,157,376 bytes. Sampling
can include other workloads and miss short peaks. This short, closed-mask run
does not demonstrate an 85 ms end-to-end cardiac simulation or estimate a
full cardiac-cycle cost.

The [run record](evidence/sparse-voxel-vulkan-run.json),
[case reports](evidence/sparse-voxel-vulkan-reports.json) and
[audit](evidence/sparse-voxel-vulkan-audit.json) retain per-run checks, timing,
resource limits and hashes. Complete populations, source maps, executable,
logs and selected source snapshots remain local in
`data/coronary-healthy-validation/sparse-voxel-vulkan-v1` and
`sparse-voxel-vulkan-audit-v1`; selected source hashes do not cover the entire
dependency closure. Focused CPU tests and explicit hardware GPU tests pass on
Rust 1.88 and 1.95; strict GPU-feature solver Clippy passes on both and the
Rust 1.88 workspace check passes.

To reproduce, restore the exact earlier 192³ geometry, compact CPU artifacts
and audits. The runner requires the documented hardware/sysfs interface and
refuses to overwrite its fixed output directory:

```sh
cargo +1.88.0 build --release -p hemo-solver-3d --features gpu --example sparse_voxel_vulkan --locked --offline
python scripts/run_sparse_voxel_vulkan.py
OPENBLAS_NUM_THREADS=1 timeout 180s python scripts/audit_sparse_voxel_vulkan.py
cargo +1.88.0 test -p hemo-solver-3d --features gpu --test sparse_voxel_gpu --locked --offline -- --ignored
```

The source coordinate scale and waveform timing remain unverified; ports remain
sparsely sampled and closed. General 3D pressure accuracy, anatomical boundary
conditions, coupling, FSI, independent physiological validation and clinical
use remain open. The earlier Beltrami pressure-refinement failure is unchanged.
This work remains local and is not in the earlier private GitHub checkpoint.
