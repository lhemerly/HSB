"""Independently check the predeclared synthetic dynamic slab experiment.

Requires NumPy. Usage: python3 scripts/audit_electrical_dynamics_demo.py
  SOURCE.vtu ELECTRICAL_RUN COARSE_RUN MEDIUM_RUN FINE_RUN
"""
import csv
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

if len(sys.argv) != 6 or not __debug__:
    raise SystemExit('usage: audit_electrical_dynamics_demo.py SOURCE ELECTRICAL COARSE MEDIUM FINE (without -O)')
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
for run in runs:
    cfg = json.loads((run / 'config.json').read_text())
    receipt = json.loads((run / 'run.json').read_text())
    assert receipt['mesh_sha256'] == sha(source)
    assert receipt['activation_sha256'] == sha(electrical / 'activation.csv')
    for name, key in [('config.json', 'config_sha256'), ('trace.csv', 'trace_sha256'), ('diagnostics.csv', 'diagnostics_sha256'), ('series.pvd', 'series_sha256')]:
        assert sha(run / name) == receipt[key], (run, name)
    series = ET.parse(run / 'series.pvd').getroot().findall('./Collection/DataSet')
    assert len(series) == len(receipt['frames']) == 13
    fixed = np.logical_and(x >= cfg['clamp_box_min_m'], x <= cfg['clamp_box_max_m']).all(axis=1)
    mass = np.zeros(len(x))
    for j in range(4):
        np.add.at(mass, cells[:, j], cfg['density_kg_m3'] * vol / 4)
    E, nu = cfg['young_modulus_pa'], cfg['poisson_ratio']
    mu, bulk = E / (2 * (1 + nu)), E / (3 * (1 - 2 * nu))
    fiber = np.array(cfg['fiber'])
    max_residual = 0.0
    trace = rows(run / 'trace.csv')
    assert len(trace) == 13 * 3
    assert [int(r['node_id']) for r in trace] == cfg['probe_nodes'] * 13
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
        assert np.all(u[fixed] == 0) and np.all(v[fixed] == 0) and np.all(a[fixed] == 0)
        for row, node in zip(trace[index * 3:(index + 1) * 3], cfg['probe_nodes']):
            assert abs(float(row['time_s']) - frame['time_s']) < 1e-12
            for vector, names in ((u, ('ux_m', 'uy_m', 'uz_m')), (v, ('vx_m_s', 'vy_m_s', 'vz_m_s')), (a, ('ax_m_s2', 'ay_m_s2', 'az_m_s2'))):
                assert np.array_equal(np.array([float(row[k]) for k in names]), vector[node])
        t = arr(p.find('./CellData/DataArray[@Name="active_tension_pa"]'))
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
        residual = np.linalg.norm((assembled + mass[:, None] * a)[~fixed])
        max_residual = max(max_residual, residual)
        assert residual <= 2e-12, (run, index, residual)
    previous_energy = 0.0
    diagnostics = rows(run / 'diagnostics.csv')
    assert len(diagnostics) == cfg['steps']
    for index, row in enumerate(diagnostics, 1):
        assert int(row['step']) == index
        energy = float(row['kinetic_energy_j']) + float(row['passive_strain_energy_j'])
        work, residual = float(row['active_work_j']), float(row['energy_residual_j'])
        assert abs((energy - previous_energy - work) - residual) < 1e-20
        assert abs(residual) <= max(cfg['absolute_energy_residual_j'], cfg['relative_energy_residual'] * max(abs(previous_energy), abs(energy), abs(work)))
        assert float(row['free_residual_norm_n']) <= cfg['absolute_force_tolerance_n']
        assert float(row['minimum_jacobian']) > 0
        previous_energy = energy
    traces.append(np.array([[float(r[k]) for k in ('ux_m', 'uy_m', 'uz_m')] for r in trace]))
    print(run, 'independent max free residual N:', max_residual, 'steps:', len(diagnostics))
coarse_difference = np.linalg.norm(traces[1] - traces[0], axis=1).max()
fine_difference = np.linalg.norm(traces[2] - traces[1], axis=1).max()
print('maximum medium-coarse displacement difference m:', coarse_difference)
print('maximum fine-medium displacement difference m:', fine_difference)
assert fine_difference < coarse_difference
print('predeclared synthetic checks passed')
