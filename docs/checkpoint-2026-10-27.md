# Engineering checkpoint — 2026-10-27

The cardiovascular digital twin is a substantial research implementation, not
a complete or clinically validated system. The detailed history, evidence and
private-backup index are in [the current checkpoint](checkpoint-current.md) and
the [specification tracker](implementation-status.md).

## Implemented

- Eighteen Rust crates provide clinical and mesh ingestion, segmentation and
  geometry tools, intervention revisions, 0D/1D circulation, REST and MCP
  adapters, and durable individual-case storage.
- Experimental 3D work includes a direct CPU/Vulkan flow solver, fluid/port
  measurements, public coronary reference preparation, and neural velocity
  models. Their validated scopes are narrower than the requested complete
  physiological pipeline.
- Synthetic chamber and vascular-action scenario grids have passed their
  stated numerical and independent terminal-segment checks. Those results are
  model experiments, not clinical treatment comparisons.
- The retained-case reader validates records and identities; its compatibility
  audit covers 70 selected historical synthetic cases. Public deployment and
  licensing are not complete.

The selected dataset policy is individual de-identified cases, with disclosure;
public model/CFD assets are the research inputs. Approximately 85 ms for the
ordinary geometric bypass operation is accepted for now. That decision does
not cover the full pipeline or other latency targets.

## Critical open work

1. The pressure boundary for general oblique 3D flow remains unaccepted. The
   [link-wise candidate](pressure-oblique-link-closure.md) completed its four
   synthetic runs, but exceeded the fixed transverse-flow limit on the coarse
   grid. The [wall-aware follow-up](pressure-oblique-wall-virtual.md) also
   failed, including nonpositive populations in two refined runs.
2. The latest coronary velocity model failed its validation gates; no accepted
   unsteady pressure-capable model or complete 3D/0D/1D integration exists.
   Source units and absolute timestamps for the healthy public coronary case
   remain unverified. Its hypothesized periodic endpoints also failed full-field
   closure, despite close boundary flows.
3. End-to-end scan-to-intervention evaluation, anatomical labeling, patient
   calibration, intervention prediction, clinical accuracy, WSS/OSI acceptance,
   and full-system performance remain incomplete.
4. Public scientific dataset hosting, licensing, consent/governance and
   operational publication remain unfinished. Metadata removal does not prove
   anatomical anonymity.
5. General geometry robustness, broader hardware and input support, secure
   deployment controls and complete memory-lifetime guarantees remain open.

## Verification scope

Each experiment's linked report specifies the exact source, cases, gates and
audits it covers; failed runs are retained. Earlier workspace and hardware
checks apply to their frozen source snapshots and are not claimed as fresh
full-workspace tests of this checkpoint. `cargo fmt --all -- --check` and
`git diff --check` passed when preparing this checkpoint.

## Private backup

The private [GitHub repository](https://github.com/lhemerly/heart) contains the
source, tests, scripts, specifications, reports and compact evidence. Its
[checkpoint supplement](https://github.com/lhemerly/heart/releases/tag/user-checkpoint-2026-10-27)
adds the 25 new research data files, including preserved failed runs, to the
earlier private release backups. The [coverage record](evidence/user-checkpoint-backup-coverage.json)
reconciles 40,779 files against 44 previous release manifests; each new archive
member was independently checked against its path, size and SHA-256. Earlier
remote archives were not downloaded again for this reconciliation.

Restore the earlier releases in chronological order as described in the
[backup index](checkpoint-current.md), then download the new supplement, check
its checksums and extract it at the repository root:

```sh
gh release download user-checkpoint-2026-10-27 --repo lhemerly/heart --dir checkpoint-latest
(cd checkpoint-latest && sha256sum -c SHA256SUMS)
tar -I zstd -xf checkpoint-latest/heart-user-checkpoint-supplement.tar.zst
```

Rebuildable `target/`, Python environments, caches, nested Git metadata and
symlinks are excluded; the included external assets remain subject to their
source terms. This private backup is not the public scientific dataset.
