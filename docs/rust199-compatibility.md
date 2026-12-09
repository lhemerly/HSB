# Rust 1.99 compatibility

The hosted stable toolchain advanced to Rust 1.99. Its `clippy::chunks_exact_to_as_chunks` lint rejected fixed-size slice iteration under the workspace's warnings-denied policy. The [CI storage correction run](https://github.com/lhemerly/heart/actions/runs/40246530394) passed the Rust 1.88 job and stable workspace tests, then failed this stable Clippy check. The earlier runner disk exhaustion is addressed by disabling development/test debug information and incremental compilation in CI.

The compatibility patch replaces constant-size `chunks_exact` and `chunks_exact_mut` iteration with the array-based `as_chunks` and `as_chunks_mut` interfaces available at the Rust 1.88 minimum. It preserves grouping, order and ignored-remainder behavior. Runtime-sized chunk iteration remains as before. One independent glTF test now passes the fixed-size byte array directly to `f32::from_le_bytes`.

Ten files change across geometry, intervention examples, input formats and the experimental surrogate. There are no changes to equations, units, dependency versions, acceptance thresholds, generated wire contracts or retention behavior. The preceding [physical-field acceptance record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/volume-fields-checks.json) remains frozen.

The [local acceptance record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/rust199-checks.json) pins 251 source/contract/fixture/script files, 23 successful commands, six numerical artifacts and three native executables. It records:

- **318 workspace tests** on Rust 1.99 with default features and **318** on Rust 1.88 with CPU-only release features; Clippy with warnings denied and formatting on both toolchains.
- A GPU-enabled compile check and **four actual Vulkan hardware regressions** on the AMD Radeon RX 6600 XT.
- **48 independent NumPy checks** of physical fields. All authored inputs and numerical outputs exactly equal the preceding physical-field record after excluding only its two measured wall-time fields.
- Byte-identical native preprocessing graphs for both supplied full-size synthetic volumes.
- All eleven model stages passing the existing reference thresholds for sample 0018 on CPU/GPU and sample 0019 on GPU, with two untraced repeats matching exactly in each run. Cross-compiler CPU inference is checked against the fixed f32 tolerances, not asserted bit-identical to the prior compiler.

The three formatting/Clippy commands completed immediately before the collector and are explicitly marked as such; their logs are retained rather than rerunning successful work. The initial failed lint diagnostic is also preserved. Source hashes are checked throughout the sequential collection.

Hosted CI is a separate observation: inspect the relevant commit in [GitHub Actions](https://github.com/lhemerly/heart/actions). Local test success is not a claim that a hosted run has completed.

The system's scientific limits are unchanged. Reproducing a released model's calculations does not establish physical units, held-out accuracy or clinical suitability. The [current checkpoint](checkpoint-current.md) lists the remaining full-system work.
