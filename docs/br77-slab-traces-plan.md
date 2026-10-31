# Reproducible BR77 slab traces for external comparison

This protocol produces Heart-side traces for the same synthetic,
volume-projected Beeler–Reuter slab used in the [spatial study](beeler-reuter-spatial-plan.md).
It does not run CEPS or establish that its physical inputs match.

Before running, use the shared slab mesh with refinement factor 1, 2 or 4;
the experiment is bounded to 40,000 steps, 0.0005 ms per step, ending at
20 ms. The effective tensor, default cell state, -40 mV threshold, 1 ms
0.5 µA/mm² stimulation and volume projection match the projected-source
study. Refine factor 8 is intentionally excluded from this trace fixture to
bound runtime; the separate finer spatial study already covers it.

Record each of the eight cell states at 0.1 ms intervals at the 27 common
points x = {0, 3, 6} mm and y,z = {0, 0.5, 1} mm, plus per-node projected
stimulus and per-node activation times. Include explicit units, model
configuration and mesh identity in the manifest. Do not publish a completed
manifest until all time steps and output files are finished. Preserve a new
output directory on failure for inspection; never overwrite an existing one.

For refinements 2 and 4, independently audit all counts and finite values,
probe/node coordinates, strictly ordered and complete time grids, unit
conventions, initial states and projected-source integral. Compare near- and
far-face common-point activation times against the previously archived
projected-source observations to `2e-12 s` absolute, and verify each recorded
activation lies within its sampled voltage crossing bracket, allowing one
0.1 ms sample interval. These checks validate trace extraction for this
fixture, not its physical accuracy. Preserve any mismatch.

The optional numerical comparison tool will require an external CSV normalized
to the exact Heart probe labels, coordinates, sample times, mV and headers. It
must reject missing, duplicate, nonfinite, reordered or mismatched samples;
report numerical differences only. It cannot establish mesh, conductivity,
stimulus, units or solver provenance from an asserted CSV, and must not claim
CEPS was run. A real CEPS comparison requires independent setup verification
and predeclared acceptance limits, and the suite remains unsuitable for
medical decisions.

## Observed Heart-side results

The refinement-2 and refinement-4 runs completed. Each produced 5,427 trace
rows (27 points at 201 times), a per-node activation file and a per-node
stimulus file. Every node activated by the end time. The independent Python
audit reassembled the nodal source from the exported tetrahedra, checked the
analytic source integral, validated point/time grids and state bounds, and
confirmed every recorded probe activation was bracketed by its sampled
voltage crossing. The maximum difference from the corresponding archived
near/far activation values was **0 seconds** for both runs.

Controlled mutations to source, activation, nonfinite voltage and completion
status were rejected by the audit. A self-comparison of the normalized trace
returned zero error; a controlled 2 mV offset was measured correctly, while
coordinate, time, nonfinite, row-order and missing-row mutations were
rejected. These are software checks, not an independent physical comparison.
A deliberately interrupted run left a partial trace and no `run.json`; this
is a process-interruption check, not a power-loss durability guarantee. Invalid
refinement and existing-directory guard checks also passed. The [receipt](evidence/br77-slab-traces.json)
records source and output hashes.

Generate and audit a fixture from the repository root (both output paths must
be new):

```sh
cargo run -p hemo-electrophysiology --release --example run_br77_slab --locked -- 2 /tmp/heart-br77-traces-r2
cargo run -p hemo-electrophysiology --example export_br77_slab --locked -- 2 /tmp/heart-br77-mesh-r2
python3 scripts/audit_br77_slab_traces.py /tmp/heart-br77-traces-r2 /tmp/heart-br77-mesh-r2 docs/evidence/beeler-reuter-spatial-projected-observation.log
```

`trace.csv` contains sample-major probe records with all cell variables;
`activation.csv` contains all vertex activation times in seconds, and
`stimulus.csv` contains all projected current densities and lumped volumes.
The manifest records the fixed protocol and per-run work counts. The stimulus
integral is a discrete current-density-times-volume quantity, not total
physical current. The raw files for the observed runs remain outside the checkout in the
workspace's `validation/br77-traces-v1` directory and can be regenerated;
they are synthetic outputs, not patient data. The run manifest names the
shared mesh fixture and refinement; the audit receipt additionally binds the
actual exported mesh hash and the output hashes.

For a separately obtained, normalized external voltage CSV with headers
`probe_id,x_m,y_m,z_m,time_ms,voltage_mv` and the exact Heart sample-major
ordering, run:

```sh
python3 scripts/compare_br77_slab_traces.py /tmp/heart-br77-traces-r2 external-normalized.csv
```

The tool reports absolute/RMS voltage differences and threshold times derived
from the 0.1 ms sampled traces. It performs no interpolation to align
mismatched time grids and gives no comparison acceptance or provenance claim.
The supplied CSV's model, stimulus, units, mesh, boundary conditions and
external-solver identity must be independently verified. In particular, no
CEPS run, source-load match or clinical validation has been observed.
