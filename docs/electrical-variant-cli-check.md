# Electrical gate-rate selection in the mesh runner

`hemo-sim electrical` accepts the optional configuration field `equation_variant`: `cellml` (the default if omitted) or `ceps-rounded`. The latter switches three BR77 gate-rate coefficients to the CEPS convention studied in the [single-cell comparison](ceps-br77-cell-reference.md). The runner records the resolved value in `run.json`; the config snapshot and its hash are retained. Unknown values and `null` are rejected before creating an output directory. Older configurations continue to select CellML. Both variants are historical mammalian research models, not patient-specific or clinical simulators.

## Observed synthetic check

On the supplied 625-node, 2,304-tetrahedron slab, both 40,000-step runs completed with all 625 nodes crossing the configured threshold. For each variant, `trace.csv`, `activation.csv` and `stimulus.csv` matched the corresponding independently invoked HEART slab example byte for byte. This confirms configuration plumbing and regression behavior; both paths use the same numerical implementation and are not independent tissue-solver validation.

A one-way static mechanics snapshot also consumed the CEPS-rounded electrical run. An independent assembly audit reported free-node residual `2.24e-13 N` against `1.92e-12 N` tolerance. Its synthetic material, boundary constraints and tension law remain illustrative; this is not a validated electromechanics model. The [evidence record](evidence/electrical-variant-cli.json) includes identities and checks.

## Reproduce

```sh
cargo build --release -p hemo-sim --locked
cargo build --release -p hemo-electrophysiology --example run_br77_slab --locked
./target/release/hemo-sim electrical --mesh examples/electrical/br77-slab-r2.vtu \
  --config examples/electrical/br77-slab-r2-ceps-rounded.json --output /tmp/heart-rounded-electrical
./target/release/examples/run_br77_slab 2 /tmp/heart-rounded-slab 1 ceps-rounded
cmp /tmp/heart-rounded-electrical/trace.csv /tmp/heart-rounded-slab/trace.csv
cmp /tmp/heart-rounded-electrical/activation.csv /tmp/heart-rounded-slab/activation.csv
cmp /tmp/heart-rounded-electrical/stimulus.csv /tmp/heart-rounded-slab/stimulus.csv
./target/release/hemo-sim electrical-mechanics --mesh examples/electrical/br77-slab-r2.vtu \
  --electrical-run /tmp/heart-rounded-electrical --config examples/electrical/br77-static-mechanics.json \
  --output /tmp/heart-rounded-mechanics
python3 scripts/audit_electrical_mechanics_demo.py examples/electrical/br77-slab-r2.vtu /tmp/heart-rounded-electrical /tmp/heart-rounded-mechanics
```

All output directories must be new. The Python audit requires NumPy; the runners do not. Actual CEPS tissue execution, matched physical setup, convergence and clinical validation remain open.
