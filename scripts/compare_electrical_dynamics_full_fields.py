"""Check informed 0.12 s loaded slab refinement on all nodes and saved times.

Usage: python3 compare_electrical_dynamics_full_fields.py COARSE MEDIUM FINE
Requires NumPy. It complements the independent force/energy audit; it does
not establish spatial convergence, an external solver comparison or clinical use.
"""
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

if len(sys.argv) != 4 or not __debug__:
    raise SystemExit('usage: compare_electrical_dynamics_full_fields.py COARSE MEDIUM FINE (without -O)')
runs = [Path(p) for p in sys.argv[1:]]
fields = []
configs = []
receipts = []
for run, dt, steps, cadence in zip(runs, (.0005, .00025, .000125), (240, 480, 960), (20, 40, 80)):
    config = json.loads((run / 'config.json').read_text())
    receipt = json.loads((run / 'run.json').read_text())
    assert receipt['status'] == 'completed'
    assert config['dt_s'] == dt and config['steps'] == steps and config['save_every_steps'] == cadence
    assert config['maximum_total_cell_applications'] == 60_000_000_000
    assert receipt['maximum_total_cell_applications'] == 60_000_000_000
    assert hashlib.sha256((run / 'config.json').read_bytes()).hexdigest() == receipt['config_sha256']
    assert len(receipt['frames']) == 13
    sampled = []
    for index, frame in enumerate(receipt['frames']):
        assert frame['step'] == index * cadence and abs(frame['time_s'] - index * .01) < 1e-12
        data = (run / frame['file']).read_bytes()
        assert hashlib.sha256(data).hexdigest() == frame['sha256']
        piece = ET.fromstring(data).find('./UnstructuredGrid/Piece')
        arrays = []
        for name in ('displacement_m', 'velocity_m_s'):
            element = piece.find('./PointData/DataArray[@Name="' + name + '"]')
            assert element is not None
            values = np.fromstring(element.text or '', sep=' ').reshape(-1, 3)
            assert values.shape == (receipt['nodes'], 3) and np.isfinite(values).all()
            arrays.append(values)
        sampled.append(arrays)
    fields.append(np.asarray(sampled))
    configs.append({k: v for k, v in config.items() if k not in ('dt_s', 'steps', 'save_every_steps')})
    receipts.append(receipt)
assert configs[0] == configs[1] == configs[2]
for key in ('mesh_sha256', 'electrical_run_sha256', 'activation_sha256', 'nodes', 'tetrahedra'):
    assert receipts[0][key] == receipts[1][key] == receipts[2][key]
assert configs[0].get('surface_traction') is not None
passed = True
for field, name, limit, unit in [(0, 'displacement', 5e-7, 'm'), (1, 'velocity', .002, 'm/s')]:
    differences = []
    for lo, hi in ((0, 1), (1, 2)):
        norms = np.linalg.norm(fields[hi][:, field] - fields[lo][:, field], axis=2)
        flat = int(np.argmax(norms))
        index, node = np.unravel_index(flat, norms.shape)
        differences.append(float(norms[index, node]))
        print(name, 'medium-coarse' if lo == 0 else 'fine-medium', 'max', differences[-1], unit, 'time_s', index * .01, 'node', node)
    passed &= differences[1] < differences[0] and differences[1] <= limit
    print(name, 'informed gate', 'passed' if differences[1] < differences[0] and differences[1] <= limit else 'FAILED', 'limit', limit, unit)
if not passed:
    raise SystemExit('full-field refinement failed at least one declared gate')
print('full-field informed refinement gates passed')
