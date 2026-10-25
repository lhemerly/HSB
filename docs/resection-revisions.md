# Native resection revisions, flow and retention

`Intervention::Resection { planes }` now composes the [validated geometry layer](resection-geometry.md) with immutable anatomy revisions, native twin assembly and individual-case retention. It keeps the intersection of the planes' nonpositive halfspaces and **seals every new cut terminal**. All surviving components remain explicit; this operation does not infer physiological routing or reconnect vessels.

## Anatomy and annotations

After resection, `AnatomyRevision::lumen()` exposes the tagged closed lumen. `surface()` is its display view: physical vessel wall plus cut closures, with surviving original ports open. Radius queries use the tagged physical wall, excluding all artificial caps. Repeated resection preserves those roles, including nonplanar closures made by intersecting planes.

Every terminal has a private-session `TerminalId`, a current branch/end address and a sealed flag. Splitting a branch preserves the identity of a surviving original endpoint. A cut replacing an endpoint receives a new identity even if its branch number and end orientation are unchanged. Retained cut endpoints keep their identities across later cuts. These IDs are independent of face-provenance plane numbers and never enter the scientific record.

Wall patches and historical intervals intersect the retained branch correspondence. Removed portions disappear from current annotations; retained pieces receive mapped normalized coordinates and physical anchors. Distributed resistance multipliers follow every retained piece. A distal `FlowRestriction::Closed` survives only if that original distal endpoint survives; it cannot migrate to a newly cut stump. New cut closure is instead a terminal boundary law, applicable at either branch end.

`AppliedIntervention::applied_interval` is now optional: existing single-interval actions retain their serialized interval, while resection uses `None`. Its `current_intervals()` covers surviving pieces of source branches whose known paths were truncated or split by that action. Fully removed anatomy has no current interval. Complete branch correspondence, cut endpoints, boundary patches, component membership and geometry diagnostics remain in private revision history. Consequently, retained scientific annotations describe current anatomy and are not a count of every historical procedure.

The revision engine works on a clone and assigns the new revision ID only after the entire ordered batch succeeds. Geometry, correspondence, annotation and work-limit failures leave the source untouched. Material-only occlusion and further resection can follow resection. [Stent/angioplasty after resection](post-resection-expansion.md) now preserves tagged lumen roles. [bypass after resection](post-resection-bypass.md) now preserves those roles and retained terminal identities. Earlier expansion and bypass can precede resection.

## Boundary conditions and revision selection

Native twin assembly assigns `TerminalCondition::Closed` to every sealed cut endpoint. The anatomy interface also rejects attempts to override a sealed endpoint with an inflow, pressure, RCR or circuit condition. `BoundaryConditions::with_closed_ports` adds explicit closures without overwriting existing conditions.

`DigitalTwin` retains an internal archive of original-terminal conditions keyed by stable identity. Surviving terminals keep their waveforms and RCR/circuit parameters. Removed terminals leave the active network but retain their saved conditions for selecting an earlier or sibling revision. Reconfiguration updates conditions for the original terminals currently present. Sealed cut ports need no archive entries and always remain closed.

Switching between prescribed and coupled circulation while original terminals are absent is rejected: select a revision containing all original terminals and configure that revision first. Assembly options and the current circuit configuration still apply on selection; incompatible saved circuit indices or numerical limits fail before changing live state. The direct `NetworkConfiguration::for_revision` helper only has conditions available in its source and cannot restore a missing original port; the owning twin supplies the archive for that operation.

Disconnected sealed components can be assembled and simulated in a prescribed network. A coupled circulation must retain at least one explicit arterial circuit connection; removing all of them fails before commit. Neither a new reservoir nor a replacement physiological connection is invented.

The lifecycle's retention preflight and complete fresh-network assembly both precede commit. Success cancels stale workers, clears prior results and revision-specific regions, and resets arterial and optional cardiac state to configured initial values. Regions follow the established revision-invalidation policy; they are not silently remapped. Failure preserves revision, configuration, numerical state, result, regions and worker reservation.

## Individual-case retention

The existing scientific projection now emits the already-defined `resection` intervention kind for retained current intervals. It uses the same fixed allowlist, rounded branch measurements and relabeled topology. Cut coordinates/normals, meshes, cap identities, terminal UUIDs, revision IDs and raw history remain outside the retained record. A retention-limit failure rejects the candidate before state or checkpoint commit. The individual-case disclosure and acknowledgment policy are unchanged.

## Reproduction and evidence

```sh
cargo test --release -p hemo-intervene --test resection_revisions --locked
cargo test --release -p hemo-twin-state --test twin --locked
cargo test --release -p hemo-lifecycle --test checkpoints --locked
cargo build --release -p hemo-lifecycle --example resection_workflow --locked
python3 scripts/validate_resection_revision.py
```

The [release workflow](evidence/resection-revision-workflow.json) exercises distal bypass truncation, two disconnected retained middle vessels, and graft-middle removal through native revisions, flow, revision selection, checkpoints and final local publication. Python independently checks retained path intervals, annotation remapping, terminal identity/conditions, physical-wall radii, storage balance, rounded anatomy and sampled hemodynamic means. The host mesh and graph exactly match the preceding frozen bypass fixture. These are reused synthetic comparisons, not independent patient or CFD validation.

The [check record](evidence/resection-revision-checks.json) pins 198 source/contract/fixture/script files, 15 successful commands and three release artifacts. **261 full-workspace release tests pass on Rust 1.95.0 with default features and 261 on Rust 1.88.0 CPU-only**, with Clippy warnings denied on both and formatting checked. Both actual RX 6600 XT tests pass. Source, log, artifact, current-executable, frozen-baseline and retained-case hashes were verified. Unit/integration tests additionally cover repeated cuts, preserved old cut identities, start-end closure orientation, removed distal restrictions, RCR/circuit restoration, stale jobs, failed assembly, retention limits and rollback. Existing native and HTTP/MCP post-bypass regressions remain part of the checks; they do not establish a resection transport endpoint.

[REST/MCP resection inputs](resection-adapters.md) are now implemented; post-resection bypass remains unfinished. Local retained-case files do not establish external dataset hosting or licensing. Radii remain wall clearances with a circular-area approximation in the flow model. The accepted approximately 85 ms standalone bypass observation remains unchanged and is not a full-resection latency claim.
