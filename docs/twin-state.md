# Anatomy assembly and twin state

`hemo-twin-state` is the application layer between immutable anatomy, the 1D/RCR solver and future service adapters. It contains no HTTP server, filesystem access, async scheduler or neural model loader. Its production dependencies are Core, Geometry, Interventions (CPU feature set), 1D Solver and Dataset. GPU intervention engines can still be passed through the existing `MeshDeformer` interface when a caller enables that backend. No simulator depends on twin state.

## Anatomy-to-network assembly

`NetworkAnatomy` supplies a validated centerline graph, effective wall properties at a branch coordinate, material discontinuities, a branch restriction and sealed-terminal status. `AnatomyRevision` implements this port. The adapter accepts general graphs, including cycles and disconnected components, although automatic anatomy revision extraction still constructs terminal trees.

The assembler sorts branches by their IDs, joins their shared endpoint indices and divides each material interval into pieces no longer than the configured maximum. Each piece samples the radius and wall at its midpoint and assumes a circular reference area `pi r²`. These are geometric/modeling approximations, not measured cross-sectional areas. A separate opt-in native research path can supply [explicit midpoint section areas](cross-section-area-plan.md#native-use-and-limits), with caller-provided in-memory provenance; the default and service paths remain unchanged. The input reference pressure is also the initial pressure; all initial vessel flows are zero. RCR initial pressures remain explicit in their boundary records. Patient-specific loading, prestress and a cardiac limit cycle are not inferred.

Material boundaries are hard cuts. Subdivision occurs separately within each interval, avoiding tiny accidental pieces when a patch boundary nearly coincides with an otherwise uniform grid cut. An interval below the configured minimum length is rejected, not merged across a material change. Default maximum/minimum segment lengths are 5 mm/1 micrometre, with a 0.5 mm target cell length and at least eight cells per piece. The default limits allow 100,000 pieces and one million total cells; actual accepted counts also obey the solver's node, degree and per-vessel limits. These defaults are controls on work and discretization, not accuracy recommendations.

`BoundaryConditions` binds **terminal branch ports** `(branch_id, Start|End)` to explicit pressure/flow waveforms, RCR outlets, closed ports or approximate transmissive boundaries. Every degree-one anatomical endpoint needs exactly one condition. Duplicate, missing, unknown and internal-junction conditions are rejected. Flow waveforms use local branch orientation at either end. A rebuilt revision remaps these stable branch ports to its new internal solver node indices.

Finite resistance factors apply to every piece of their branch. Complete closure applies only to the last piece's end port, retaining branch storage and its upstream connections. Here “end” follows the supplied branch direction; it is not inferred from an anatomical label. The [network contract](networks.md) defines the resulting equations and closed-junction behavior.

`AssembledNetwork` exposes an immutable numerical view, exact piece-to-branch intervals and terminal-node mappings. Its frames resolve physical boundary states and report branch inlet/outlet pressure and flow plus lumen volume. A frame carries source simulation time. It does not contain 3D velocity, WSS, FFR or an invented spatial field.

## Revision ownership

`DigitalTwin::new` requires a root `AnatomyRevision`, complete network configuration, resource limits and the exact current dataset policy acknowledgment. It checks acknowledgment before assembly. A future ingress adapter must additionally check it **before** reading/processing clinical uploads. The acknowledged policy is individual de-identified scientific case retention; this module does not yet finalize or publish a case.

The twin owns a bounded map of immutable anatomy revisions, an active revision, network configuration, current numerical state, a state generation, regions of interest and the latest successful result. Public views do not permit callers to replace numerical arrays or revision identities independently.

Applying interventions first creates the candidate anatomy and assembles its complete fresh network. Only success commits both. Failures preserve the original anatomy, numerical state, regions, result and any running job. A successful change cancels old work, clears the latest result and revision-specific regions, then resets the network to its configured resting state. Selecting a retained revision or changing network configuration also rebuilds initial state. Bypass and resection revisions follow stable terminal identities before assembly. Resection creates sealed cut endpoints and removes absent originals from the active network. A private archive retains original waveform, RCR and circuit conditions for selecting older or sibling revisions; reconfiguration updates surviving originals. See the [resection revision contract](resection-revisions.md) for circulation-mode and post-resection operation limits. The owning lifecycle can validate scientific retention against the immutable candidate before the twin commits it. Configuration changes preserve regions because geometry is unchanged. No pressure/flow state is transferred silently between anatomies.

Regions use validated branch intervals and carry their anatomy revision. Retained roots, active revisions and parents of retained children cannot be removed. A caller can remove an inactive leaf to release a branch within the revision budget. Shared anatomy and returned results obey Rust ownership: memory is released when the last owner drops it, not merely when one map entry is removed.

## Worker transactions and cancellation

The worker protocol is:

1. `prepare_simulation` reserves one job and copies the numerical state. The job carries a random job ID, twin ID, anatomy revision and state generation.
2. `SimulationJob::execute` runs outside the twin lock and returns a completion, including an error outcome when it fails. Sampling and work budgets cover the **whole request**, not each output interval independently.
3. `commit_simulation` checks the ticket against the current reservation and identities. Only a matching successful completion replaces the numerical state, increments the generation and installs the latest result. Errors release a matching reservation without committing any interval. A wrong-twin or stale completion does not disturb a newer reservation.

Results include their revision, twin, run ID, resulting generation, source times, accepted/attempted steps and integrated volume ledger. An externally retained `Arc<SimulationResult>` remains an immutable historical result after an intervention; it cannot become the active result under a new revision.

`cancel_simulation`, a successful reconfiguration/revision change, or dropping the twin sets the job's shared cancellation flag. The network polls control between steps, trial attempts and vessel sweeps, and immediately before committing an advance. This is cooperative cancellation, not a hard deadline or immediate release of an executing worker's buffers. Direct callers that abandon a job/completion must cancel its reservation. The [lifecycle layer](lifecycle.md) wraps jobs/completions in cancellation leases, so dropping a managed worker cancels its own reservation and the next prepare can reap it.

Default limits are 32 retained revisions, 128 regions, 10,000 frames, one million total branch-plus-compartment frame records, one million accepted steps and two million trial attempts per run. `advance_bounded` tightens the solver's own per-call limits with the remaining whole-run budget and restores the configured limits after success. A failing late output interval discards the entire worker result. Limits do not claim bounded wall-clock time independent of hardware, allocation or host load.

## Evidence and remaining integration

```sh
cargo test -p hemo-twin-state -p hemo-solver-1d --locked
cargo run --release -p hemo-twin-state --example twin_workflow --locked
```

Tests cover deterministic assembly under branch reordering, physical length coverage, cycles, branched flow into both forward- and reverse-oriented RCR outlets, storage conservation, exact material interfaces, restriction placement and allocation limits. State tests use actual surface-to-Voronoi extraction and stenting: they check worker execution, continuation in time, policy acknowledgment, fresh state after revision changes, failed-assembly rollback, stale and wrong-twin rejection, cancellation, dropped-twin notification, and whole-run output/work budgets. The solver control regression cancels after work has started and checks complete rollback, including capacitor state.

`twin_workflow` demonstrates a synthetic root, baseline run, stent revision, cancellation of the old reserved worker and a fresh post-stent run through these public interfaces. Both runs retain separate provenance and time-resolved branch data. It publishes no case and establishes no clinical treatment effect.

The [recorded workflow](evidence/twin-workflow.json) preserves source/binary hashes and all 31 output frames for each 0.03-second simulation. The baseline accepted 1,168 steps and the stented network 1,654. Their summed volume residuals were approximately `3.38e-22 m³` and `1.77e-22 m³`. These are conservation observations for this synthetic run; they do not quantify anatomical, constitutive or clinical accuracy. The full local process took about 0.14 seconds in one observation, including anatomy extraction and revision work; it is not a latency benchmark distribution.

The lifecycle layer now provides TTL eviction, a concurrent owned session registry, durable de-identified checkpoints and dataset finalization/reconciliation. REST/WebSocket and MCP adapters consume this state boundary. The [closed circulation integration](cardiac-integration.md) connects the numerical coupling module to twin workers, REST/MCP inputs and retained provenance. Workers continue cardiac and arterial state together; successful revisions reset both. Complete memory cleanup/page locking, GPU spatial-field ownership, patient calibration and trained 3D inference remain unfinished. Checkpoint recovery publishes the last saved scientific snapshot without restoring raw twin state; see [checkpoint contracts](checkpoints.md).

`SimulationJob::execute_observed` emits borrowed provisional frames outside the twin lock; the original `execute` is its no-op-observer wrapper. Identity includes a monotonic reservation sequence independent of committed state generation. Cancellation/failure never commits the observed frames, and only lifecycle commit marks them canonical. No Tokio or transport dependency enters this crate.

After bypass, stent/angioplasty uses the geometry module's topology-guided Voronoi refresh while preserving branch IDs and external terminal ancestry. New network assembly and retention preflight still precede commit. Refresh-budget or geometry failures leave prior results and active worker reservations intact; success cancels stale work and resets the arterial and optional cardiac initial state. See the [post-bypass integration](post-bypass-expansion.md).
