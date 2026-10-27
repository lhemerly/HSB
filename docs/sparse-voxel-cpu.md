# Compact-fluid voxel CPU adapter

`voxel::sparse` adds a separate experimental CPU path that stores D3Q19
populations only for fluid cells. A bounded construction pass maps the dense
mask to compact fluid IDs and precomputes the pull source for each of the 19
populations. Periodic wrapping, fluid-solid bounce-back, reciprocal optional
internal barriers, forcing and both collision modes follow the existing voxel
solver. The dense solver, its default collision mode and its limits remain
unchanged. This CPU adapter has no anatomical open-port conditions. A separate [Vulkan backend](sparse-voxel-vulkan.md) now uses the same compact state.

The domain accepts existing SI `Config` values with its own explicit admission
limits: 3–512 cells per axis, at most 10 million bounding cells, 500,000 fluid
cells, 8,192 steps and 500 million fluid-cell updates per trial. It rejects
malformed masks and nonreciprocal barriers. Compact state restoration validates
shape, finite moments and physical time, but cannot authenticate its source.
Trials use separate buffers; rejection, cancellation or failure does not mutate
the committed state. Output fields follow ascending original dense cell IDs.

## Software validation

The [predeclared plan](sparse-voxel-cpu-plan.md) compared compact and dense CPU
runs on all-fluid and irregular solid masks, including wrapped links, internal
barriers, zero and nonzero forcing and both collision modes. Every fluid
population matched bit for bit after one and seven steps; mass diagnostics and
SI fields matched exactly. Split trials, source-index reconstruction, state
preservation and invalid input, cancellation and resource-limit tests passed.
These are software equivalence tests against the existing numerical method, not
independent validation of its physical accuracy.

A closed, static-mask feasibility run used the previously audited 192³ public
development mask and conservatively blocked the 59 source-boundary-hit links
at both ends. It began with zero centered populations and applied no forcing.
Both collision modes completed two steps, passed the fixed Mach and mass-drift
commit limits, and matched their one-plus-one-step split trials bit for bit.
The [independent audit](evidence/sparse-voxel-192-audit.json) reconstructed all
59 barrier pairs, all **3,750,144** compact pull indices, both saved SI field arrays, and the initial and final masses; the field reconstruction matched exactly. Legacy and corrected net
mass drifts were `3.73e-8` and `2.22e-16`, respectively, and both reported zero
Mach for this stationary case. These are endpoint values, not proof of exact
per-step conservation.

For this mask, one dense 19-population f32 state would contain 537,919,488
bytes. One compact state contains 15,000,576 bytes; the compact pull-index
array adds another 15,000,576 bytes and the dense-ID array 789,504 bytes. These
are component sizes, not a measurement of whole-process or GPU memory. The
recorded CPU process peaked at 143,776 KiB RSS and took 0.469 s including setup,
verification and output; compact-domain construction took 0.061 s and the
individual two-step legacy/corrected trials took 0.049/0.051 s. The process used 0.573 s user CPU and 0.059 s system CPU. These are single
local measurements, not a cardiac-cycle runtime or real-time claim. The source
coordinate scale and corresponding timestep remain unverified.

The [run record](evidence/sparse-voxel-192-run.json),
[case report](evidence/sparse-voxel-192-report.json) and
[audit](evidence/sparse-voxel-192-audit.json) preserve hashes, acceptance
results, timing and resource use. Full populations, source indices, barriers,
fields, binary and source snapshots remain local under
`data/coronary-healthy-validation/sparse-voxel-192-v3` and
`sparse-voxel-192-audit-v4`. The earlier v1 and v2 runs are retained; v2 added CPU accounting, and v3
followed a rejected-commit test. All nine v3 numerical arrays reproduced v2 bit
for bit. Selected source hashes do
not cover the full dependency closure. Thirteen focused sparse and dense voxel tests pass on Rust
1.88 and 1.95, strict solver Clippy passes on both, and the Rust 1.88 workspace
check passes.

Reproduce after restoring the exact archived 192³ grid and audit. The runner
uses a fixed output directory and refuses to overwrite it:

```sh
cargo +1.88.0 build --release -p hemo-solver-3d --example sparse_voxel_192 --locked --offline
python scripts/run_sparse_voxel_192.py
OPENBLAS_NUM_THREADS=1 timeout 180s python scripts/audit_sparse_voxel_192.py
cargo +1.88.0 test -p hemo-solver-3d --test sparse_voxel --test voxel --test voxel_barriers --locked --offline
```

The source case still has sparsely sampled ports and unresolved boundary links.
The zero-flow run does not validate anatomical flow, pressure, interfaces,
fluid–structure interaction or clinical use. The [Vulkan backend](sparse-voxel-vulkan.md) has separate synthetic parity evidence. Moving boundaries, port conditions and comparison with an independent anatomical flow reference remain open.
This work is local and has not been added to the earlier private checkpoint.
