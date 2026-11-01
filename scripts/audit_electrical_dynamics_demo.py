"""Independently check the predeclared synthetic dynamic slab experiment.

Requires NumPy. Pass SOURCE.vtu ELECTRICAL_RUN and either one run or three
coarse, medium, fine runs. Three-run mode checks probe-grid refinement.
"""
import csv
import hashlib
import itertools
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

if len(sys.argv) not in (4, 6) or not __debug__:
    raise SystemExit('usage: audit_electrical_dynamics_demo.py SOURCE ELECTRICAL RUN [MEDIUM FINE] (without -O)')
source, electrical, *runs = map(Path, sys.argv[1:])

def arr(element, dtype=float):
    return np.fromstring(element.text or '', sep=' ', dtype=dtype)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rows(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))

root = ET.parse(source).getroot().find('./UnstructuredGrid/Piece')
x = arr(root.find('./Points/DataArray')).reshape(-1, 3)
cells = arr(root.find('./Cells/DataArray[@Name="connectivity"]'), int).reshape(-1, 4)
activation = np.array([float(r['activation_s']) if r['activation_s'] else np.nan for r in rows(electrical / 'activation.csv')])
B = np.transpose(x[cells[:, 1:]] - x[cells[:, 0, None]], (0, 2, 1))
inv = np.linalg.inv(B)
vol = np.abs(np.linalg.det(B)) / 6
grad = np.concatenate((-inv.sum(axis=1)[:, None, :], inv), axis=1)
traces = []
frame_counts = []
configuration = None
time_steps = []
for run in runs:
    cfg = json.loads((run / 'config.json').read_text())
    comparable = {k: v for k, v in cfg.items() if k not in ('dt_s', 'steps', 'save_every_steps', 'maximum_total_cell_applications')}
    if configuration is None:
        configuration = comparable
    else:
        assert comparable == configuration, 'simulation configurations differ beyond the time grid or work limit'
    time_steps.append(cfg['dt_s'])
    receipt = json.loads((run / 'run.json').read_text())
    assert receipt['mesh_sha256'] == sha(source)
    assert receipt['activation_sha256'] == sha(electrical / 'activation.csv')
    for name, key in [('config.json', 'config_sha256'), ('trace.csv', 'trace_sha256'), ('diagnostics.csv', 'diagnostics_sha256'), ('series.pvd', 'series_sha256')]:
        assert sha(run / name) == receipt[key], (run, name)
    series = ET.parse(run / 'series.pvd').getroot().findall('./Collection/DataSet')
    frame_count = cfg['steps'] // cfg['save_every_steps'] + 1
    assert cfg['steps'] % cfg['save_every_steps'] == 0
    assert len(series) == len(receipt['frames']) == frame_count
    frame_counts.append(frame_count)
    fixed = np.logical_and(x >= cfg['clamp_box_min_m'], x <= cfg['clamp_box_max_m']).all(axis=1)
    mass = np.zeros(len(x))
    for j in range(4):
        np.add.at(mass, cells[:, j], cfg['density_kg_m3'] * vol / 4)
    E, nu = cfg['young_modulus_pa'], cfg['poisson_ratio']
    mu, bulk = E / (2 * (1 + nu)), E / (3 * (1 - 2 * nu))
    fiber = np.array(cfg['fiber'])
    full_force = np.zeros_like(x)
    load = cfg.get('surface_traction')
    if load is not None:
        counts = {}
        for cell in cells:
            for face in itertools.combinations(map(int, cell), 3):
                key = tuple(sorted(face))
                counts[key] = counts.get(key, 0) + 1
        total_area = 0.0
        face_count = 0
        for face, count in counts.items():
            points = x[list(face)]
            if count == 1 and np.logical_and(points >= load['box_min_m'], points <= load['box_max_m']).all():
                area = np.linalg.norm(np.cross(points[1] - points[0], points[2] - points[0])) / 2
                total_area += area
                face_count += 1
                for node in face:
                    full_force[node] += area * np.array(load['traction_pa']) / 3
        assert face_count == receipt['surface_traction']['faces'] and face_count > 0
        assert abs(total_area - 1e-6) < 1e-16
        assert np.allclose(full_force.sum(axis=0), [3e-5, 0, 0], rtol=0, atol=1e-14)
    else:
        assert receipt.get('surface_traction') is None
    max_residual = 0.0
    trace = rows(run / 'trace.csv')
    assert len(trace) == frame_count * 3
    assert [int(r['node_id']) for r in trace] == cfg['probe_nodes'] * frame_count
    for index, (frame, entry) in enumerate(zip(receipt['frames'], series)):
        assert entry.attrib['file'] == frame['file']
        assert abs(float(entry.attrib['timestep']) - frame['time_s']) < 1e-12
        assert abs(frame['time_s'] - index * 0.01) < 1e-12
        path = run / frame['file']
        assert sha(path) == frame['sha256']
        p = ET.parse(path).getroot().find('./UnstructuredGrid/Piece')
        assert np.array_equal(arr(p.find('./Points/DataArray')).reshape(-1, 3), x)
        assert np.array_equal(arr(p.find('./Cells/DataArray[@Name="connectivity"]'), int).reshape(-1, 4), cells)
        u, v, a = [arr(p.find('./PointData/DataArray[@Name="' + name + '"]')).reshape(-1, 3) for name in ('displacement_m', 'velocity_m_s', 'acceleration_m_s2')]
        assert np.isfinite(u).all() and np.isfinite(v).all() and np.isfinite(a).all()
        assert np.all(u[fixed] == 0) and np.all(v[fixed] == 0) and np.all(a[fixed] == 0)
        for row, node in zip(trace[index * 3:(index + 1) * 3], cfg['probe_nodes']):
            assert abs(float(row['time_s']) - frame['time_s']) < 1e-12
            for vector, names in ((u, ('ux_m', 'uy_m', 'uz_m')), (v, ('vx_m_s', 'vy_m_s', 'vz_m_s')), (a, ('ax_m_s2', 'ay_m_s2', 'az_m_s2'))):
                assert np.array_equal(np.array([float(row[k]) for k in names]), vector[node])
        t = arr(p.find('./CellData/DataArray[@Name="active_tension_pa"]'))
        assert np.isfinite(t).all()
        elapsed = frame['time_s'] - activation[cells]
        expected = np.where((elapsed >= 0) & (elapsed < cfg['pulse_duration_s']), cfg['peak_tension_pa'] * np.sin(np.pi * elapsed / cfg['pulse_duration_s']) ** 2, 0).sum(axis=1) / 4
        assert np.allclose(t, expected, rtol=1e-13, atol=1e-11)
        F = np.eye(3) + np.einsum('nij,njk->nik', np.transpose(u[cells[:, 1:]] - u[cells[:, 0, None]], (0, 2, 1)), inv)
        J = np.linalg.det(F)
        assert (J > 0).all()
        Q = np.transpose(np.linalg.inv(F), (0, 2, 1))
        I = (F * F).sum(axis=(1, 2))
        P = mu * J[:, None, None] ** (-2 / 3) * (F - Q * (I / 3)[:, None, None]) + bulk * (J - 1)[:, None, None] * Q
        P += t[:, None, None] * np.einsum('ni,j->nij', np.einsum('nij,j->ni', F, fiber), fiber)
        local = vol[:, None, None] * np.einsum('nij,naj->nai', P, grad)
        assembled = np.zeros_like(x)
        for j in range(4):
            np.add.at(assembled, cells[:, j], local[:, j])
        external = full_force * (min(frame['time_s'] / load['ramp_duration_s'], 1.0) if load else 0.0)
        residual = np.linalg.norm((assembled + mass[:, None] * a - external)[~fixed])
        max_residual = max(max_residual, residual)
        assert residual <= min(2e-12, 2 * cfg['absolute_force_tolerance_n']), (run, index, residual)
    previous_energy = 0.0
    diagnostics = rows(run / 'diagnostics.csv')
    assert len(diagnostics) == cfg['steps']
    for index, row in enumerate(diagnostics, 1):
        assert int(row['step']) == index
        energy = float(row['kinetic_energy_j']) + float(row['passive_strain_energy_j'])
        work, external_work, residual = float(row['active_work_j']), float(row.get('external_work_j', 0)), float(row['energy_residual_j'])
        assert abs((energy - previous_energy - work - external_work) - residual) < 1e-20
        assert abs(residual) <= max(cfg['absolute_energy_residual_j'], cfg['relative_energy_residual'] * max(abs(previous_energy), abs(energy), abs(work), abs(external_work)))
        assert float(row['free_residual_norm_n']) <= cfg['absolute_force_tolerance_n']
        assert float(row['minimum_jacobian']) > 0
        previous_energy = energy
    traces.append(np.array([[float(r[k]) for k in ('ux_m', 'uy_m', 'uz_m')] for r in trace]))
    print(run, 'independent max free residual N:', max_residual, 'steps:', len(diagnostics))
assert len(set(frame_counts)) == 1
if len(runs) == 1:
    print('single-run independent checks passed')
    raise SystemExit(0)
assert np.isclose(time_steps[0], 2 * time_steps[1], rtol=1e-12, atol=0)
assert np.isclose(time_steps[1], 2 * time_steps[2], rtol=1e-12, atol=0)
coarse_difference = np.linalg.norm(traces[1] - traces[0], axis=1).max()
fine_difference = np.linalg.norm(traces[2] - traces[1], axis=1).max()
print('maximum medium-coarse displacement difference m:', coarse_difference)
print('maximum fine-medium displacement difference m:', fine_difference)
assert fine_difference < coarse_difference
print('predeclared synthetic checks passed')
