# Compact CPU pressure-node boundaries

`voxel::sparse::pressure` adds a separately selected experimental pressure-node
mode to the compact CPU solver. Each node has a named port and an explicitly
selected adjacent interior fluid node. After interior collision, its pressure
population is reconstructed from that adjacent node's non-equilibrium
component and the supplied end-of-step gauge pressure. Pressure uses the same
reference density and equation-of-state scale as the existing aligned
pressure-channel adapter. The method does not itself map a source surface to
nodes or validate an oblique or anatomical port.

The pressure domain retains the compact pull-source map and supports multiple
named ports. Every boundary node and its selected interior neighbor must be
fluid, directly axis-adjacent without wrapping, joined by an unblocked link and
unambiguous; every port must have at least one interior exchange link. Unknown
or duplicate ports/nodes, missing schedule entries, unsupported body force,
invalid pressure targets, nonpositive populations and excessive initial Mach
are rejected. Schedules are end-of-step pressures, bounded to 8,192 steps,
500 million fluid-cell updates and one million port samples per trial. A
pressure trial is separate from the committed state, and cancellation, failure
or rejected commit leaves the original state intact.

Each step records a signed outward mass transfer per port, a nominal volume
rate using the fixed reference density, and the numerical interior collision
mass change. The commit check uses the **interior storage-aware mass ledger**:
final minus initial interior mass, plus all outward transfers, minus collision
mass change. It does not require zero interior mass change. These transfers are
lattice-link observations, not yet anatomical surface fluxes or interface power.

## Verification

The [fixed plan](sparse-pressure-boundary-plan.md) compared varying, unequal
and reversing pressure schedules with the established dense pressure-channel
CPU component. Both collision modes matched every final f32 population bit for
bit; individual port and collision transfers met the fixed ledger comparison.
Split trials, invalid mappings/schedules, cancellation, rejected commits,
resource checks and preservation of committed state passed. A separate
three-port irregular-mask fixture independently reconstructed all link transfers
and collision mass for a nonzero-pressure step. These tests establish software
behavior on synthetic cases; they do not establish arbitrary-port accuracy.

The final replay used the exact previously archived steady 8³, 16³ and 32³
channel cases and a 16³ pulsatile snapshot. All four final population arrays
matched their archives bit for bit. Every recorded per-step port and collision
exchange matched the archived value exactly in this run. The
[independent audit](evidence/sparse-pressure-replay-audit.json) reconstructed
transfers, collision and storage from before/after populations at three selected
steps per case; its largest normalized discrepancy was `6.42e-14` of initial
interior mass. The largest independently reconstructed selected boundary
pressure discrepancy was `4.72e-7 Pa`. These samples do not independently
recompute every time step. The archived [steady](direct-flow-pressure-boundary.md)
and [pulsatile](direct-flow-pulsatile-pressure.md) analytical checks apply to
their original aligned geometry, not to arbitrary or patient anatomy.

The [run record](evidence/sparse-pressure-replay-run.json),
[reports](evidence/sparse-pressure-replay-reports.json) and
[audit](evidence/sparse-pressure-replay-audit.json) contain the per-step
exchanges, source and artifact hashes and resource observations. The 32³,
1,450-step replay took 20.23 s and 19,324 KiB peak RSS on CPU. This compact
pressure implementation is sequential and the replay performs a separate
transaction per step; that measurement is not a controlled speed comparison
with the earlier parallel, multi-step channel run. The four-case campaign took
21.27 s; the independent audit took 0.22 s. Full selected snapshots, executable,
source snapshots and logs remain local under
`data/direct-flow-validation/sparse-pressure-replay-v4` and
`sparse-pressure-replay-audit-v3`. Selected source hashes do not cover the
complete dependency closure.

The first runner attempt stopped on an incorrect provenance-command index
before any solve. Later v2/v3 results are retained; v4 added an initial Mach
admission check and all 28 saved numerical arrays matched v3 exactly. Focused
pressure and compact CPU tests pass on Rust 1.88 and 1.95; strict GPU-feature
solver Clippy passes on both. The previously implemented closed-mask compact
Vulkan hardware tests also pass after this change, A separately tested [Vulkan pressure-node backend](sparse-pressure-vulkan.md) now shares the pressure-state contract.

To reproduce, restore the exact archived pressure-channel cases and their source
files. The runner refuses to overwrite its fixed output directory:

```sh
cargo +1.88.0 build --release -p hemo-solver-3d --example sparse_pressure_replay --locked --offline
python scripts/run_sparse_pressure_replay.py
OPENBLAS_NUM_THREADS=1 timeout 180s python scripts/audit_sparse_pressure_replay.py
cargo +1.88.0 test -p hemo-solver-3d --test sparse_pressure --test sparse_pressure_multiport --test sparse_voxel --locked --offline
```

Mapping anatomical source faces to valid pressure nodes, adequate sampling of
small openings, independent anatomical flow validation,
interface energy, moving walls and clinical use remain open. The source
coronary case's units, waveform and boundary conditions remain unverified. The
earlier Beltrami pressure-refinement failure is unchanged. This work remains
local and has not been added to the earlier private GitHub checkpoint.

## Trial acceptance diagnostics

A compact pressure trial now exposes its solver-generated diagnostics through `trial.diagnostics()` as a shared reference. The former public mutable `trial.diagnostics` field let a caller alter the values used by `commit`, including replacing the measured maximum Mach or mass residual before acceptance. The field is now private; a caller may clone and annotate a report, but those edits do not change the solver's acceptance checks. This is a source-level API change for users of the experimental compact pressure adapter.

A regression constructs a nonzero-Mach trial, changes a detached report to zero, and confirms that a zero-Mach acceptance limit still rejects the trial while the original state remains unchanged. A compile-fail documentation check enforces that the borrowed diagnostics cannot be edited. The existing CPU sparse-pressure and multiport tests pass; all GPU-feature solver targets and the mapped-port coupling example compile, and one explicitly requested Vulkan CPU/GPU parity test passes. The [check record](evidence/sparse-pressure-trial-acceptance-checks.json) lists commands and scope. This does not resolve the separate oblique pressure accuracy failures. A subsequent [solver-wide follow-up](solver-trial-acceptance.md) applies the same protection to the aligned channel and the other acceptance-controlled 3D trial types.
