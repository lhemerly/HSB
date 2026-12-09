# Local synthetic comparison bundles

The `hemo-research` executable runs the reusable 0D comparison from a
versioned JSON manifest and records the inputs and results locally. The
[example manifest](../examples/synthetic-circuit-manifest.json) defines the
previously checked eight-compartment toy circuit, its three scenarios, two
candidate restrictions, SI parameters and numerical plan. It is a synthetic
research example, not a patient case or a treatment recommendation.

For a fresh destination directory, run:

```sh
cargo +1.99.0 build --release -p hemo-research --offline --locked
target/release/hemo-research run examples/synthetic-circuit-manifest.json /tmp/heart-toy-run
target/release/hemo-research verify /tmp/heart-toy-run
target/release/hemo-research replay /tmp/heart-toy-run /tmp/heart-toy-replay
```

The destination must not exist. A bundle contains:

- `manifest.json`: exact input bytes, including case provenance, all scenario
  graphs and initial volumes, candidates, solver settings and numerical limits.
- `report.json`: each baseline and candidate status, diagnostics, summaries,
  optional differences and full sampled volume/transfer trajectories.
- `run.json`: the executable SHA-256, package and solver versions, OS,
  architecture, available CPU model, measured run-phase time and input/report
  hashes. A replay also records the original report hash and whether it matched.
- `checksums.json`: SHA-256 values for the other three fixed files.

`verify` checks those hashes and basic schema consistency. The checksum file is
not a signature: anyone able to alter the bundle can also replace its hashes.
Verification does not authenticate provenance, establish scientific validity or
fully validate the semantics of an untrusted report. The source revision in the
manifest is a caller-supplied description; the executable digest identifies the
actual binary, but the bundle alone does not prove which source produced it.
Preserve the source, lockfile and executable separately when exact build
provenance matters.

`replay` first verifies the source bundle and requires the current executable
digest to match. It writes a new bundle and requires its report to match the
original byte for byte. A matching binary does not guarantee identical floating
point behavior on every machine. The numerical solver is deterministic for the
tested environment and uses no random seed. Unexpected interruption or a write
failure can leave a partial directory; there is no crash-recovery or atomic
durability guarantee.

An invalid numerical plan is saved as `request_failed` and the command exits
nonzero. A successfully executed comparison may still contain rejected or
failed individual candidates; consult their statuses and diagnostics rather
than treating bundle creation as a numerical pass. Differences are absent when
either compared run fails its numerical checks. Inputs that cannot be parsed or
converted are rejected before a bundle is created. Input size and comparison
work and output are bounded.

The [fixed validation plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-manifest-plan.md) exercised all nine
synthetic cases, a byte-for-byte same-executable replay, malformed and oversized
inputs, rejected candidates, exhausted work, existing destinations, file
corruption, missing files and a different executable. All cases and expected
failure checks passed; all saved numerical traces matched the earlier synthetic
comparison exactly on this machine. The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-manifest.json)
and independent [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-manifest-audit.json) bind the
manifest, executable, source snapshots, checksums and raw records. The full
validation took 14.08 s; the longest process took 2.98 s and the largest peak
process RSS was 42,836 KiB. [Build checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-manifest-build-checks.json)
passed tests, formatting and Clippy on Rust 1.88 and 1.99, a workspace check and
a release build.

The input classification is a user declaration, not a de-identification or
consent check. This local path is for synthetic cases; patient data require the
separate consent, retention, access and deletion decisions in the specification.
Separate stateless [HTTP](circuit-http.md) and [MCP](circuit-mcp.md) interfaces
now expose the comparison; they do not create these durable bundles. Independent
physiological validation remains missing, as does resolution of the separate
3D pressure-refinement failure.
