"""Independent check of the three synthetic pressure-sensitivity outputs.

Usage: python3 audit_pressure_sensitivity.py SOURCE.csv LOWER NOMINAL UPPER REPORT
No clinical inference or probabilistic confidence interval is provided.
"""
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

if len(sys.argv) != 6 or not __debug__:
    raise SystemExit('usage: audit_pressure_sensitivity.py SOURCE LOWER NOMINAL UPPER REPORT (without -O)')
source, *dirs = map(Path, sys.argv[1:])
runs, output = dirs[:3], dirs[3]

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rows(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))

report = json.loads((output / 'sensitivity.json').read_text())
assert report['status'] == 'completed' and report['source_csv_sha256'] == sha(source)
assert report['probe_scenarios_sha256'] == sha(output / 'probe_scenarios.csv')
assert report['sigma_multipliers'] == {'lower': -1, 'nominal': 0, 'upper': 1}
configs, receipts, traces, loads = [], [], [], []
for run, name, coefficient in zip(runs, ('lower', 'nominal', 'upper'), (-1, 0, 1)):
    cfg = json.loads((run / 'config.json').read_text())
    receipt = json.loads((run / 'run.json').read_text())
    assert sha(run / 'run.json') == report['scenario_receipt_sha256'][name]
    assert sha(run / 'config.json') == receipt['config_sha256']
    assert sha(run / 'trace.csv') == receipt['trace_sha256']
    assert sha(run / 'load_trace.csv') == receipt['measurement_traction']['load_trace_sha256']
    assert receipt['measurement_traction']['source_csv_sha256'] == sha(source)
    assert receipt['measurement_traction']['pressure_sigma_multiplier'] == coefficient
    assert cfg['measurement_traction'].pop('pressure_sigma_multiplier') == coefficient
    configs.append(cfg); receipts.append(receipt); traces.append(rows(run / 'trace.csv')); loads.append(rows(run / 'load_trace.csv'))
assert configs[0] == configs[1] == configs[2]
for key in ('mesh_sha256', 'electrical_run_sha256', 'activation_sha256'):
    assert receipts[0][key] == receipts[1][key] == receipts[2][key]
assert len(traces[0]) == len(traces[1]) == len(traces[2]) == report['samples']
assert len(loads[0]) == len(loads[1]) == len(loads[2]) == 101
assert any(float(a['pressure_pa']) != float(b['pressure_pa']) for a, b in zip(loads[0], loads[1]))
assert any(float(a['pressure_pa']) != float(b['pressure_pa']) for a, b in zip(loads[2], loads[1]))
reported = rows(output / 'probe_scenarios.csv')
assert len(reported) == report['samples']
maxima = [(-1.0, None), (-1.0, None)]
for a, b, c, result in zip(*traces, reported):
    assert a['step'] == b['step'] == c['step'] == result['step']
    assert a['node_id'] == b['node_id'] == c['node_id'] == result['node_id']
    assert float(a['time_s']) == float(b['time_s']) == float(c['time_s']) == float(result['time_s'])
    for source_row, prefix in ((a, 'lower'), (b, 'nominal'), (c, 'upper')):
        for axis in ('x', 'y', 'z'):
            assert float(source_row['u' + axis + '_m']) == float(result[prefix + '_u' + axis + '_m'])
    for index, (other, key) in enumerate(((a, 'lower_difference_m'), (c, 'upper_difference_m'))):
        difference = math.dist([float(other['u' + axis + '_m']) for axis in ('x', 'y', 'z')], [float(b['u' + axis + '_m']) for axis in ('x', 'y', 'z')])
        assert math.isfinite(difference) and math.isclose(difference, float(result[key]), rel_tol=1e-12, abs_tol=1e-20)
        if difference > maxima[index][0]:
            maxima[index] = (difference, b)
for name, (value, row) in zip(('lower', 'upper'), maxima):
    measured = report['maximum_displacement_difference_m'][name]
    assert math.isclose(value, measured['value'], rel_tol=1e-12, abs_tol=1e-20)
    assert int(row['step']) == measured['step'] and int(row['node_id']) == measured['node_id'] and float(row['time_s']) == measured['time_s']
    assert value > 1e-9
    print(name, 'maximum probe displacement difference m:', value, 'step:', row['step'], 'node:', row['node_id'])
print('synthetic pressure sensitivity report checks passed')
