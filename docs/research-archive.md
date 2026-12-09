# Research archive

[Browse the immutable pre-cleanup snapshot](https://github.com/lhemerly/HSB/tree/a21e29aaef95c66fa3b333b456572dbdc20a2784)

HSB's working tree contains the Rust MCP and the inputs needed to build, test, and reproduce the supported workflow. Historical experiments, saved simulation reports, training artifacts, and earlier visualization assets are preserved at commit `a21e29aaef95c66fa3b333b456572dbdc20a2784`. These include the [experimental neural surrogate](https://github.com/lhemerly/HSB/tree/a21e29aaef95c66fa3b333b456572dbdc20a2784/crates/hemo-surrogate-3d), [research evidence](https://github.com/lhemerly/HSB/tree/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence), and historical [implementation notes](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/implementation-status.md). Historical commands may refer to tools that existed in earlier revisions or separately distributed research archives.

The main tree retains the small evidence files referenced by the Rust build or tests and the explicitly published README demo. Large artifacts and generated outputs should not be committed here. The legacy report templates embedded in the existing Rust runner remain until the runner's CLI and consumers are migrated.

This cleanup removes 1,990 tracked paths (449.4 MiB uncompressed) from the default checkout. It does not rewrite Git history.
