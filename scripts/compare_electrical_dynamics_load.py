"""Compare synthetic loaded and unloaded 100-step probe traces; not clinical."""
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

if len(sys.argv) != 3 or not __debug__:
    raise SystemExit('usage: compare_electrical_dynamics_load.py UNLOADED LOADED (without -O)')
paths = list(map(Path, sys.argv[1:]))
configs = [json.loads((p / 'config.json').read_text()) for p in paths]
receipts = [json.loads((p / 'run.json').read_text()) for p in paths]
assert configs[0].get('surface_traction') is None and configs[0].get('circulation_traction') is None
assert (configs[1].get('surface_traction') is not None) != (configs[1].get('circulation_traction') is not None)
for cfg in configs:
    cfg.pop('surface_traction', None)
    cfg.pop('circulation_traction', None)
    cfg.pop('provenance', None)
assert configs[0] == configs[1]
assert configs[0]['steps'] == 100 and configs[0]['dt_s'] == .001 and configs[0]['save_every_steps'] == 1
for key in ('mesh_sha256', 'electrical_run_sha256', 'activation_sha256'):
    assert receipts[0][key] == receipts[1][key]
traces = []
for path, receipt in zip(paths, receipts):
    assert receipt['status'] == 'completed'
    for file, key in [('trace.csv', 'trace_sha256'), ('config.json', 'config_sha256')]:
        assert hashlib.sha256((path / file).read_bytes()).hexdigest() == receipt[key]
    with (path / 'trace.csv').open(newline='') as f:
        traces.append(list(csv.DictReader(f)))
assert len(traces[0]) == len(traces[1]) == 303
maximum = 0.0
for a, b in zip(*traces):
    assert a['step'] == b['step'] and a['node_id'] == b['node_id']
    assert abs(float(a['time_s']) - float(b['time_s'])) < 1e-12
    values = [float(r[k]) for r in (a,b) for k in ('ux_m','uy_m','uz_m')]
    assert all(map(math.isfinite, values))
    difference = math.sqrt(sum((float(a[k]) - float(b[k])) ** 2 for k in ('ux_m','uy_m','uz_m')))
    maximum = max(maximum, difference)
assert maximum >= 1e-7
print('maximum loaded versus unloaded probe displacement difference m:', maximum)
