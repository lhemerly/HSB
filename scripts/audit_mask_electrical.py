"""Check synthetic image-mask mesh identity and electrical output consistency.

Usage: python3 audit_mask_electrical.py MESH_DIR ELECTRICAL_RUN
Requires NumPy; no physiological or clinical validation is implied.
"""
import csv
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

if len(sys.argv) != 3 or not __debug__:
    raise SystemExit('usage: audit_mask_electrical.py MESH_DIR ELECTRICAL_RUN (without -O)')
mesh_dir, run = map(Path, sys.argv[1:])

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rows(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))

def array(piece, path, dtype=float):
    element = piece.find(path); assert element is not None
    return np.fromstring(element.text or '', sep=' ', dtype=dtype)

mesh_info = json.loads((mesh_dir / 'mesh.json').read_text())
receipt = json.loads((run / 'run.json').read_text())
cfg = json.loads((run / 'config.json').read_text())
assert mesh_info['status'] == receipt['status'] == 'completed'
assert sha(mesh_dir / 'mesh.vtu') == mesh_info['mesh_sha256'] == receipt['mesh_sha256']
for filename, key in [('config.json', 'config_sha256'), ('trace.csv', 'trace_sha256'), ('activation.csv', 'activation_sha256'), ('activation.vtu', 'activation_vtu_sha256'), ('stimulus.csv', 'stimulus_sha256')]:
    assert sha(run / filename) == receipt[key]
assert cfg['mesh_scale_to_m'] == 1.0
piece = ET.parse(mesh_dir / 'mesh.vtu').getroot().find('./UnstructuredGrid/Piece')
x = array(piece, './Points/DataArray').reshape(-1,3)
cells = array(piece, './Cells/DataArray[@Name="connectivity"]', int).reshape(-1,4)
assert len(x) == receipt['nodes'] == mesh_info['vertices']
assert len(cells) == receipt['tetrahedra'] == mesh_info['tetrahedra'] == receipt['stimulated_cells']
assert np.logical_and(x >= cfg['stimulus_box_min_m'], x <= cfg['stimulus_box_max_m']).all()
B = np.transpose(x[cells[:,1:]] - x[cells[:,0,None]], (0,2,1))
volume = np.linalg.det(B) / 6
assert (volume > 0).all()
mass = np.zeros(len(x))
for j in range(4):
    np.add.at(mass, cells[:,j], volume / 4)
stimulus = rows(run / 'stimulus.csv')
activation = rows(run / 'activation.csv')
assert len(stimulus) == len(activation) == len(x)
for i, (s,a) in enumerate(zip(stimulus,activation)):
    assert int(s['node_id']) == int(a['node_id']) == i
    assert np.array_equal(np.array([float(s[k]) for k in ('x_m','y_m','z_m')]),x[i])
    assert np.array_equal(np.array([float(a[k]) for k in ('x_m','y_m','z_m')]),x[i])
    assert np.isclose(float(s['lumped_volume_m3']),mass[i],rtol=1e-12,atol=0)
    assert np.isclose(float(s['source_ua_mm2']),cfg['stimulus_ua_mm2'],rtol=1e-12,atol=1e-14)
activated = np.array([r['activation_s'] != '' for r in activation])
times = np.array([float(r['activation_s']) if r['activation_s'] else -1 for r in activation])
assert np.isfinite(times).all() and (times[activated] >= 0).all() and (times[activated] <= receipt['end_time_s']).all()
assert int(activated.sum()) == receipt['activated_nodes']
vtk = ET.parse(run / 'activation.vtu').getroot().find('./UnstructuredGrid/Piece')
assert np.array_equal(array(vtk, './Points/DataArray').reshape(-1,3),x)
assert np.array_equal(array(vtk, './Cells/DataArray[@Name="connectivity"]', int).reshape(-1,4),cells)
assert np.array_equal(array(vtk, './PointData/DataArray[@Name="activated"]', int),activated.astype(int))
assert np.array_equal(array(vtk, './PointData/DataArray[@Name="activation_time_s"]'),times)
final_voltage = array(vtk, './PointData/DataArray[@Name="final_voltage_mv"]')
assert len(final_voltage) == len(x) and np.isfinite(final_voltage).all()
trace = rows(run / 'trace.csv')
probes = cfg['probe_nodes']; count = receipt['samples_per_probe']
assert len(trace) == len(probes) * count
for i, row in enumerate(trace):
    probe = i % len(probes); sample = i // len(probes); node = probes[probe]
    assert int(row['probe_id']) == probe and int(row['node_id']) == node
    assert np.array_equal(np.array([float(row[k]) for k in ('x_m','y_m','z_m')]),x[node])
    assert abs(float(row['time_ms']) - sample * cfg['sample_every_steps'] * cfg['time_step_ms']) < 1e-9
    assert all(np.isfinite(float(row[k])) for k in ('voltage_mv','m','h','j','calcium','d','f','x1'))
    if sample == count - 1:
        assert float(row['voltage_mv']) == final_voltage[node]
print('nodes:',len(x),'tetrahedra:',len(cells),'activated:',int(activated.sum()),'end s:',receipt['end_time_s'])
print('source geometry, uniform stimulus, mass, activation and probe fields checked')
