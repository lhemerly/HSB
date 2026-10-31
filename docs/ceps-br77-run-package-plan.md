# Reproducible CEPS BR77 comparison package

The [stimulus preparation](ceps-stimulus-mapping-plan.md) resolves source-informed input mismatches but is not a complete CEPS experiment. Create a bounded candidate package for a locally supplied CEPS 25.07.04 executable and the existing refinement-2 or refinement-4 Heart traces. The package must use the audited source mesh and projected stimulus, explicit centimeter conversion, the derived equal intra/extracellular tensors, BR77 initial defaults, 27 exact matching probe coordinates, no imposed boundary condition, an explicit 20 ms period and two candidate time steps matching the Heart traces. Set P1, mass lumping and explicit ionic Euler. CEPS's first-order PDE treatment remains different from Heart's explicit diffusion, and linear tolerance, actual model settings and stimulus projection must be assessed in the real run.

CEPS 25.07.04 source describes `_probes.dat` as space-separated data with one time column, 27 voltage columns and seven named ionic columns per probe. Its actual writer uses nearest degrees of freedom rather than interpolation, emits an initial row, one row per step and an additional final output that may duplicate the final row. Build a strict normalizer that checks the file's CEPS 25.07.04 column names, every expected grid time, all data as finite, source-coordinate header and matching exact physical probe positions on the original mesh; allow at most an identical duplicate at the last time only. Sample every 0.1 ms without interpolation and feed the existing Heart comparison. Reject partial, missing, malformed, wrong-grid, mismatched-header or extra rows; do not claim external provenance merely because a file matches the format. Test with deterministic synthetic writer-shaped data and corruption cases, clearly marked as fabricated parser fixtures.

Record local commands and explicit checks to run a source-matched CEPS binary, including an MPI runtime, and require retained version, exit status, logs, YAML and mesh hashes. The configuration and parser remain unexecuted against CEPS until the actual binary and output are observed. A user-run or other environment run is evidence only after independent setup, source-current and convergence checks; one successful program exit does not make a medical prediction.

## Candidate package and observed software checks

The [case generator](../scripts/prepare_ceps_br77_case.py) builds four candidate cases: spatial refinements 2 and 4, each at `0.0005` and `0.00025 ms`. Before writing, it runs the independent stimulus audit. Each case contains a mesh, YAML and manifest with source and artifact digests. The YAML uses no explicit boundary condition and requests 27 probes and current/source outputs. It requests implicit first-order CEPS PDE stepping and explicit ionic Euler, while Heart uses explicit diffusion; matching continuum inputs does not imply matching numerical methods. CEPS configuration syntax and behavior have **not** been tested by a CEPS executable.

The [normalizer](../scripts/normalize_ceps_br77_traces.py) validates source-derived CEPS 25.07.04 headers, all 217 columns at every expected time, finite values, exact matching mesh vertices, the input hashes and the optional identical final duplicate. It writes the existing comparison format only after complete validation. The writer source picks the closest degree of freedom; the parser checks that each requested location corresponds to a unique exported mesh vertex, but only a real CEPS run can establish which actual point was selected after import and partitioning.

All four YAMLs parsed with PyYAML. Three tests passed using explicitly **fabricated** CEPS-shaped files, including files with 40,001 and 80,001 primary time rows and Heart voltages copied into their sample positions. The existing numerical comparator reported zero difference on both constructed self-comparisons. Missing, extra and duplicate data, wrong time, coordinate or state headers, nonfinite data and changed configuration were rejected. This is parser and integration evidence, not CEPS agreement. The [receipt](evidence/ceps-br77-run-package.json) records generated case, source and script hashes.

## Reproduction on a machine with CEPS dependencies

The following uses refinement 2 and the `0.0005 ms` step. The original exporter and Heart trace runner require new output directories. `$HEART_ROOT` is an absolute path to this checkout, `$HEART_WORK` is an absolute writable directory for synthetic artifacts, and `$HEART_CEPS_BIN` is an absolute path to a locally built 25.07.04 `ceps` executable. Follow the upstream [installation instructions](https://carmen.gitlabpages.inria.fr/ceps/install.html); retain the source archive and build configuration and confirm that its SHA-256 is `3baedc3e3b3da7fc8aee9861cb7879bbc1294834c6282258daad21956fe3670a`. The later documentation currently describes a newer release, so verify dependency and build compatibility for the pinned archive.

```sh
cd "$HEART_ROOT"
cargo run -p hemo-electrophysiology --release --example export_br77_slab --locked -- 2 "$HEART_WORK/slab-r2"
cargo run -p hemo-electrophysiology --release --example run_br77_slab --locked -- 2 "$HEART_WORK/heart-r2"
python3 scripts/prepare_ceps_br77_stimulus.py "$HEART_WORK/slab-r2" "$HEART_WORK/stim-r2"
python3 scripts/prepare_ceps_br77_case.py "$HEART_WORK/slab-r2" "$HEART_WORK/stim-r2" "$HEART_WORK/ceps-r2-t1" 1
```

In the case directory, with a working MPI installation and no existing `ceps-output`, retain the execution result and binary/input hashes:

```sh
cd "$HEART_WORK/ceps-r2-t1"
sha256sum "$HEART_CEPS_BIN" case.yaml slab-point-stimulus.vtk > input-sha256.txt
if mpiexec -n 1 "$HEART_CEPS_BIN" case.yaml > ceps-run.log 2>&1; then
  printf '0\n' > ceps-exit.txt
else
  result=$?
  printf '%s\n' "$result" > ceps-exit.txt
  exit "$result"
fi
```

Check the CEPS log and profiler/build records for the executable version, selected parameters, import, solver convergence and output completion. Retain these and the full source/build provenance; a binary hash alone cannot establish which source built it. The expected probe filename follows the inspected source, but is not yet observed. If the file is present, normalize and compare it without treating the numerical report as an acceptance decision:

```sh
cd "$HEART_ROOT"
python3 scripts/normalize_ceps_br77_traces.py "$HEART_WORK/slab-r2" "$HEART_WORK/ceps-r2-t1" "$HEART_WORK/ceps-r2-t1/ceps-output/br77-slab_probes.dat" "$HEART_WORK/ceps-r2-normalized.csv"
python3 scripts/compare_br77_slab_traces.py "$HEART_WORK/heart-r2" "$HEART_WORK/ceps-r2-normalized.csv"
```

Repeat with refinement 4 and both time factors, and separately generate matching Heart traces with the corresponding optional time factor. Independently check the actual node selection, loaded stimulus currents and no-flux treatment before interpreting differences; predeclare and retain comparison thresholds and failed cases. Until those runs are completed and audited, there is no CEPS tissue-solver comparison or clinical validation.
