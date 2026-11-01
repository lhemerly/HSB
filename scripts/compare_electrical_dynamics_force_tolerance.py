"""Compare finest slab output with a tighter force tolerance at all nodes.

Usage: python3 compare_electrical_dynamics_force_tolerance.py NORMAL TIGHT
This informed synthetic check requires NumPy and is not clinical validation.
"""
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

if len(sys.argv) != 3 or not __debug__:
    raise SystemExit('usage: compare_electrical_dynamics_force_tolerance.py NORMAL TIGHT (without -O)')
runs = list(map(Path, sys.argv[1:]))
configs = [json.loads((p / 'config.json').read_text()) for p in runs]
receipts = [json.loads((p / 'run.json').read_text()) for p in runs]
assert configs[0]['absolute_force_tolerance_n'] == 1e-12
assert configs[1]['absolute_force_tolerance_n'] == 1e-14
assert all(c['dt_s'] == .000125 and c['steps'] == 960 and c['save_every_steps'] == 80 for c in configs)
assert {k:v for k,v in configs[0].items() if k != 'absolute_force_tolerance_n'} == {k:v for k,v in configs[1].items() if k != 'absolute_force_tolerance_n'}
for key in ('mesh_sha256','electrical_run_sha256','activation_sha256','nodes','tetrahedra'):
    assert receipts[0][key] == receipts[1][key]
fields = []
for run, receipt in zip(runs, receipts):
    assert receipt['status'] == 'completed'
    assert hashlib.sha256((run / 'config.json').read_bytes()).hexdigest() == receipt['config_sha256']
    assert len(receipt['frames']) == 13
    samples = []
    for i, frame in enumerate(receipt['frames']):
        assert frame['step'] == 80 * i and abs(frame['time_s'] - .01 * i) < 1e-12
        data = (run / frame['file']).read_bytes()
        assert hashlib.sha256(data).hexdigest() == frame['sha256']
        piece = ET.fromstring(data).find('./UnstructuredGrid/Piece')
        arrays = []
        for name in ('displacement_m','velocity_m_s'):
            item = piece.find('./PointData/DataArray[@Name="' + name + '"]')
            assert item is not None
            values = np.fromstring(item.text or '', sep=' ').reshape(-1,3)
            assert values.shape == (receipt['nodes'],3) and np.isfinite(values).all()
            arrays.append(values)
        samples.append(arrays)
    fields.append(np.asarray(samples))
passed = True
for i, name, bound in [(0,'displacement_m',5e-8),(1,'velocity_m_s',.0002)]:
    norms = np.linalg.norm(fields[1][:,i] - fields[0][:,i], axis=2)
    frame, node = np.unravel_index(np.argmax(norms), norms.shape)
    maximum = float(norms[frame,node])
    print(name, 'maximum difference', maximum, 'limit', bound, 'time_s', frame * .01, 'node', node)
    passed &= maximum <= bound
if not passed:
    raise SystemExit('force-tolerance sensitivity gate failed')
print('informed force-tolerance sensitivity gates passed')
