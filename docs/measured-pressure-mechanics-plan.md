# Synthetic measured-pressure loading of the active solid

Before inspecting outputs, run the included fabricated five-sample pressure CSV through the active slab for 100 steps at 0.001 s, saving every step. Convert source milliseconds to seconds with `0.001`, pressure values to Pa with `2`, and select the x = 0.006 m reference face in +x. These transforms, values, 0.1–0.15 source-unit standard deviations, anatomy and material are synthetic illustrations, not real measurements. The electrical simulation ends at 0.02 s, so subsequent activation is assumed absent.

Independently verify source CSV hash, units, provenance and standard-deviation metadata; interpolate pressure and integrate the reference traction at every step; and reconstruct free-force balance, kinetic/passive energy and active/external work at all 101 states using the earlier independent audit bounds. Require the unloaded and loaded traces to differ by at least `1e-7 m` at a probe. Standard deviations remain attached to the source and are not propagated into the solid or interpreted as confidence intervals.

For a software equivalence control, extract the existing synthetic svZeroDSolver pressure field, preserving source time and value decimals through the first source point at or after 0.1 s. Add a fabricated positive standard-deviation column and configure the direct measurement path with the exact same transforms and face as the 0D replay. Require the resulting load, probe trace and diagnostics CSVs to be byte-identical to the earlier 0D replay. This compares two input paths using the same solver waveform; it is not independent physiological or external-solver validation. Preserve failed checks. Reject malformed or non-increasing data, nonpositive reported standard deviations, missing source files, out-of-range mechanics times and conflicting load modes.

## Observed result

The first attempt correctly surfaced an endpoint handling defect: cumulative time arithmetic reached slightly beyond the exact final sample and the runner rejected the case. The command was corrected to snap differences of at most `64 * f64::EPSILON` seconds to a source endpoint; a separate test still rejects a source ending `1e-10 s` early. The corrected fabricated five-point run completed and passed independent checks on all 101 saved states. Its maximum reconstructed free-force norm was `2.518e-15 N`, maximum passive-energy discrepancy was `4.99e-22 J`, and maximum external-work discrepancy was `3.24e-27 J`. Its greatest loaded–unloaded probe displacement difference was `5.271e-6 m`. The source's standard-deviation range was retained as `0.1–0.15` in the declared source units; it was not propagated to mechanics. A modified source file was rejected by the independent identity check.

A second run used 101 source values extracted from the synthetic 0D solver output with invented standard deviations. Its `load_trace.csv`, `trace.csv` and `diagnostics.csv` were byte-identical to the earlier 0D-driven run, and its independent field/force/work audit passed. This verifies the two input routes for the same numerical waveform; it is not an independent model comparison. [Evidence](evidence/measured-pressure-mechanics.json) records hashes and checks.

## Reproduce

Follow [the direct-input instructions](measured-pressure-mechanics-cli.md) to create the electrical run and `measurement-solid-run`. Then run:

```sh
python3 scripts/audit_electrical_dynamics_energy.py examples/electrical/br77-slab-r2.vtu \
  /private/path/electrical-run /private/path/measurement-solid-run \
  examples/electrical/synthetic-pressure-measurements.csv
```

To reproduce the same-waveform control, first create the synthetic 0D run and its mechanics replay as described in [the 0D replay instructions](circulation-electrical-mechanics-cli.md). Choose paths that do not exist and substitute the actual 0D output path below:

```sh
python3 - <<'PY'
import csv, json
from pathlib import Path
source = Path('/private/path/four-chamber-run/output.csv')
data = Path('/tmp/synthetic-0d-derived-pressure.csv')
with source.open(newline='') as f, data.open('x', newline='') as g:
    w = csv.writer(g, lineterminator='\n'); w.writerow(['time', 'value', 'stddev'])
    count = 0
    for row in csv.DictReader(f):
        if row['name'] == 'pressure:left_ventricle:aortic':
            w.writerow([row['time'], row['y'], '10']); count += 1
            if float(row['time']) >= 0.1:
                break
    assert count >= 2
c = json.loads(Path('examples/electrical/br77-svzerod-traction.json').read_text())
m = c.pop('circulation_traction'); m.pop('field')
m['source_provenance_asserted'] = 'synthetic 0D-derived values with fabricated standard deviations'
c['measurement_traction'] = m
with Path('/tmp/synthetic-0d-derived-config.json').open('x') as f:
    json.dump(c, f, indent=2); f.write('\n')
PY
./target/release/hemo-sim electrical-dynamics --mesh examples/electrical/br77-slab-r2.vtu \
  --electrical-run /private/path/electrical-run --pressure-data /tmp/synthetic-0d-derived-pressure.csv \
  --config /tmp/synthetic-0d-derived-config.json --output /tmp/synthetic-0d-derived-solid
for file in trace.csv diagnostics.csv load_trace.csv; do
  cmp /private/path/loaded-solid-run/$file /tmp/synthetic-0d-derived-solid/$file || break
done
python3 scripts/audit_electrical_dynamics_energy.py examples/electrical/br77-slab-r2.vtu \
  /private/path/electrical-run /tmp/synthetic-0d-derived-solid /tmp/synthetic-0d-derived-pressure.csv
```

The `loaded-solid-run` in the comparison is the **0D-driven** mechanics output from the referenced instructions, not the fabricated direct-input example. The audit requires Python 3 and NumPy; the runner is Rust. No real patient data were used in this study.

The independent energy audit requires NumPy with at least a 63-bit `longdouble` mantissa for its extended-precision strain-energy reconstruction. The Rust simulation runner has no NumPy dependency.
