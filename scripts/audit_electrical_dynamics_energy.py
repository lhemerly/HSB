"""Independently reassemble an activation-driven slab run saved at every step.

Requires Python 3 and NumPy. Do not run with -O.
Usage: python3 scripts/audit_electrical_dynamics_energy.py SOURCE.vtu ELECTRICAL_RUN DYNAMIC_RUN [PRESSURE_SOURCE]
"""
import csv
import hashlib
import itertools
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

if np.finfo(np.longdouble).nmant < 63:
    raise SystemExit('this audit requires an extended-precision NumPy longdouble')

if len(sys.argv) not in (4, 5) or not __debug__:
    raise SystemExit('usage: audit_electrical_dynamics_energy.py SOURCE ELECTRICAL RUN [PRESSURE_SOURCE] (without -O)')
source, electrical, run = map(Path, sys.argv[1:4])
pressure_source = Path(sys.argv[4]) if len(sys.argv) == 5 else None


def array(element, dtype=float):
    assert element is not None
    return np.fromstring(element.text or '', sep=' ', dtype=dtype)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def csv_rows(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def close(actual, expected, absolute, relative):
    assert np.isfinite(actual) and np.isfinite(expected)
    return abs(actual - expected) <= absolute + relative * max(abs(actual), abs(expected))


cfg = json.loads((run / 'config.json').read_text())
receipt = json.loads((run / 'run.json').read_text())
assert receipt['status'] == 'completed' and receipt['mesh_sha256'] == sha(source)
assert receipt['activation_sha256'] == sha(electrical / 'activation.csv')
assert receipt['electrical_run_sha256'] == sha(electrical / 'run.json')
assert cfg['steps'] == 100 and cfg['dt_s'] == 0.001 and cfg['save_every_steps'] == 1
assert cfg['relative_energy_residual'] == 0.01 and cfg['absolute_energy_residual_j'] == 1e-21
for name, key in [('config.json', 'config_sha256'), ('trace.csv', 'trace_sha256'), ('diagnostics.csv', 'diagnostics_sha256'), ('series.pvd', 'series_sha256')]:
    assert sha(run / name) == receipt[key]
original = ET.parse(source).getroot().find('./UnstructuredGrid/Piece')
x = array(original.find('./Points/DataArray')).reshape(-1, 3)
cells = array(original.find('./Cells/DataArray[@Name="connectivity"]'), int).reshape(-1, 4)
activations = np.array([float(r['activation_s']) if r['activation_s'] else np.nan for r in csv_rows(electrical / 'activation.csv')])
B = np.transpose(x[cells[:, 1:]] - x[cells[:, 0, None]], (0, 2, 1))
inv = np.linalg.inv(B)
vol = np.abs(np.linalg.det(B)) / 6
grad = np.concatenate((-inv.sum(axis=1)[:, None, :], inv), axis=1)
# Independently assemble the energy in extended precision. The ordinary
# double-precision stress calculation below remains a separate force check.
ld = np.longdouble
xl = x.astype(ld)
Bl = np.transpose(xl[cells[:, 1:]] - xl[cells[:, 0, None]], (0, 2, 1))
det_bl = np.einsum('ni,ni->n', Bl[:, :, 0], np.cross(Bl[:, :, 1], Bl[:, :, 2]))
invl = np.stack((np.cross(Bl[:, :, 1], Bl[:, :, 2]), np.cross(Bl[:, :, 2], Bl[:, :, 0]), np.cross(Bl[:, :, 0], Bl[:, :, 1])), axis=1) / det_bl[:, None, None]
voll = np.abs(det_bl) / 6
mass = np.zeros(len(x))
for j in range(4):
    np.add.at(mass, cells[:, j], cfg['density_kg_m3'] * vol / 4)
fixed = np.logical_and(x >= cfg['clamp_box_min_m'], x <= cfg['clamp_box_max_m']).all(axis=1)
E, nu = cfg['young_modulus_pa'], cfg['poisson_ratio']
mu, bulk = E / (2 * (1 + nu)), E / (3 * (1 - 2 * nu))
fiber = np.array(cfg['fiber'])
full_force = np.zeros_like(x)
load = cfg.get('surface_traction')
circ = cfg.get('circulation_traction')
measured = cfg.get('measurement_traction')
assert (circ is not None or measured is not None) == (pressure_source is not None)
assert sum(v is not None for v in (load, circ, measured)) <= 1
pressure_times = pressure_values = load_rows = None
if circ is not None:
    circulation_dir = pressure_source
    source_receipt = json.loads((circulation_dir / 'execution.json').read_text())
    assert source_receipt['status'] == 'passed' and source_receipt['units'] == 'unverified'
    ref = receipt['circulation_traction']
    for key in ('field', 'time_scale_s_per_unit', 'time_offset_s', 'pressure_scale_pa_per_unit', 'pressure_offset_pa', 'source_time_unit_asserted', 'source_pressure_unit_asserted', 'direction'):
        assert ref[key] == circ[key]
    assert sha(circulation_dir / 'execution.json') == ref['source_receipt_sha256']
    assert sha(circulation_dir / 'case.json') == source_receipt['case_sha256'] == ref['source_case_sha256']
    assert sha(circulation_dir / 'source.json') == source_receipt['source_sha256']
    assert sha(circulation_dir / 'output.csv') == source_receipt['result']['csv_sha256'] == ref['source_csv_sha256']
    assert source_receipt['solver_sha256'] == ref['source_solver_sha256']
    assert sha(run / 'load_trace.csv') == ref['load_trace_sha256']
    load_rows = csv_rows(run / 'load_trace.csv')
    assert len(load_rows) == 101
    pressure_times, pressure_values = [], []
    with (circulation_dir / 'output.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            if row['name'] == circ['field']:
                pressure_times.append(float(row['time']) * circ['time_scale_s_per_unit'] + circ['time_offset_s'])
                pressure_values.append(float(row['y']) * circ['pressure_scale_pa_per_unit'] + circ['pressure_offset_pa'])
    assert len(pressure_times) >= 2 and np.isfinite(pressure_times).all() and np.isfinite(pressure_values).all()
    pressure_times, pressure_values = np.asarray(pressure_times), np.asarray(pressure_values)
    assert np.all(np.diff(pressure_times) > 0)
    assert pressure_times[0] <= 0 and pressure_times[-1] >= cfg['steps'] * cfg['dt_s']
    load = {'box_min_m': circ['box_min_m'], 'box_max_m': circ['box_max_m'], 'traction_pa': circ['direction']}
elif measured is not None:
    ref = receipt['measurement_traction']
    for key in ('time_scale_s_per_unit', 'time_offset_s', 'pressure_scale_pa_per_unit', 'pressure_offset_pa', 'source_time_unit_asserted', 'source_pressure_unit_asserted', 'source_provenance_asserted', 'direction'):
        assert ref[key] == measured[key]
    multiplier = measured.get('pressure_sigma_multiplier', 0.0)
    assert np.isfinite(multiplier) and abs(multiplier) <= 3
    assert ref.get('pressure_sigma_multiplier', 0.0) == multiplier
    assert sha(pressure_source) == ref['source_csv_sha256']
    assert sha(run / 'load_trace.csv') == ref['load_trace_sha256']
    load_rows = csv_rows(run / 'load_trace.csv')
    assert len(load_rows) == 101
    with pressure_source.open(newline='') as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames in (['time', 'value'], ['time', 'value', 'stddev'])
        with_stddev = 'stddev' in reader.fieldnames
        source_rows = list(reader)
    assert len(source_rows) == ref['source_samples'] and len(source_rows) >= 2
    assert with_stddev == ref['source_standard_deviation_present']
    if with_stddev:
        sigmas = np.array([float(row['stddev']) for row in source_rows])
        assert np.isfinite(sigmas).all() and (sigmas > 0).all()
        assert ref['source_standard_deviation_range'] == [float(sigmas.min()), float(sigmas.max())]
    else:
        assert multiplier == 0
        assert ref['source_standard_deviation_range'] is None
    pressure_times = np.array([float(row['time']) * measured['time_scale_s_per_unit'] + measured['time_offset_s'] for row in source_rows])
    pressure_values = np.array([(float(row['value']) + multiplier * float(row.get('stddev', 0))) * measured['pressure_scale_pa_per_unit'] + measured['pressure_offset_pa'] for row in source_rows])
    assert np.isfinite(pressure_times).all() and np.isfinite(pressure_values).all()
    assert np.all(np.diff(pressure_times) > 0)
    assert pressure_times[0] <= 0 and pressure_times[-1] >= cfg['steps'] * cfg['dt_s']
    load = {'box_min_m': measured['box_min_m'], 'box_max_m': measured['box_max_m'], 'traction_pa': measured['direction']}
if load is not None:
    face_counts = {}
    for cell in cells:
        for face in itertools.combinations(map(int, cell), 3):
            key = tuple(sorted(face))
            face_counts[key] = face_counts.get(key, 0) + 1
    selected_area = 0.0
    selected_faces = 0
    for face, count in face_counts.items():
        if count != 1:
            continue
        points = x[list(face)]
        if np.logical_and(points >= load['box_min_m'], points <= load['box_max_m']).all():
            area = np.linalg.norm(np.cross(points[1] - points[0], points[2] - points[0])) / 2
            selected_area += area
            selected_faces += 1
            for node in face:
                full_force[node] += area * np.array(load['traction_pa']) / 3
    reference = receipt['circulation_traction'] if circ is not None else receipt['measurement_traction'] if measured is not None else receipt['surface_traction']
    assert selected_faces == reference['faces'] and selected_faces > 0
    assert abs(selected_area - reference['reference_area_m2']) <= 1e-16
    resultant_key = 'resultant_n_per_pa' if circ is not None or measured is not None else 'full_resultant_n'
    assert np.allclose(full_force.sum(axis=0), reference[resultant_key], rtol=0, atol=1e-14)
    assert np.allclose(full_force.sum(axis=0), selected_area * np.array(load['traction_pa']), rtol=1e-12, atol=1e-16)
    # Preserve the original fixed slab gate in its historical study.
    if sha(source) == '91135e30b2102eaf8e2f7f74722c5204a8ab4d9e6e4b9f105cdb7a1f5d16d21f':
        assert abs(selected_area - 1e-6) <= 1e-16
        assert np.allclose(full_force.sum(axis=0), [1e-6 if circ is not None or measured is not None else 3e-5, 0, 0], rtol=0, atol=1e-14)
else:
    assert receipt.get('surface_traction') is None
frames = receipt['frames']
series = ET.parse(run / 'series.pvd').getroot().findall('./Collection/DataSet')
diagnostics = csv_rows(run / 'diagnostics.csv')
assert len(frames) == len(series) == 101 and len(diagnostics) == 100
last_u = last_active = last_external = None
first_energy = last_energy = None
total_work = 0.0
total_external_work = 0.0
max_force_error = max_kinetic_error = max_strain_error = max_work_error = 0.0
max_external_work_error = 0.0
previous_logged_energy = 0.0
for step, (frame, entry) in enumerate(zip(frames, series)):
    assert frame['step'] == step and entry.attrib['file'] == frame['file']
    assert abs(frame['time_s'] - step * cfg['dt_s']) < 1e-12
    assert abs(float(entry.attrib['timestep']) - frame['time_s']) < 1e-12
    path = run / frame['file']
    assert sha(path) == frame['sha256']
    p = ET.parse(path).getroot().find('./UnstructuredGrid/Piece')
    assert np.array_equal(array(p.find('./Points/DataArray')).reshape(-1, 3), x)
    assert np.array_equal(array(p.find('./Cells/DataArray[@Name="connectivity"]'), int).reshape(-1, 4), cells)
    u, v, a = [array(p.find('./PointData/DataArray[@Name="' + name + '"]')).reshape(-1, 3) for name in ('displacement_m', 'velocity_m_s', 'acceleration_m_s2')]
    t = array(p.find('./CellData/DataArray[@Name="active_tension_pa"]'))
    assert np.isfinite(u).all() and np.isfinite(v).all() and np.isfinite(a).all() and np.isfinite(t).all()
    assert np.all(u[fixed] == 0) and np.all(v[fixed] == 0) and np.all(a[fixed] == 0)
    elapsed = frame['time_s'] - activations[cells]
    expected_tension = np.where((elapsed >= 0) & (elapsed < cfg['pulse_duration_s']), cfg['peak_tension_pa'] * np.sin(np.pi * elapsed / cfg['pulse_duration_s']) ** 2, 0).sum(axis=1) / 4
    assert np.allclose(t, expected_tension, rtol=1e-13, atol=1e-11)
    F = np.eye(3) + np.einsum('nij,njk->nik', np.transpose(u[cells[:, 1:]] - u[cells[:, 0, None]], (0, 2, 1)), inv)
    J = np.linalg.det(F)
    assert np.isfinite(J).all() and (J > 0).all()
    invT = np.transpose(np.linalg.inv(F), (0, 2, 1))
    invariant = (F * F).sum(axis=(1, 2))
    Ppassive = mu * J[:, None, None] ** (-2 / 3) * (F - invT * (invariant / 3)[:, None, None]) + bulk * (J - 1)[:, None, None] * invT
    Pactive = t[:, None, None] * np.einsum('ni,j->nij', np.einsum('nij,j->ni', F, fiber), fiber)
    passive_local = vol[:, None, None] * np.einsum('nij,naj->nai', Ppassive, grad)
    active_local = vol[:, None, None] * np.einsum('nij,naj->nai', Pactive, grad)
    passive_force, active_force = np.zeros_like(x), np.zeros_like(x)
    for j in range(4):
        np.add.at(passive_force, cells[:, j], passive_local[:, j])
        np.add.at(active_force, cells[:, j], active_local[:, j])
    if circ is not None or measured is not None:
        assert pressure_times[0] - 64 * np.finfo(float).eps <= frame['time_s'] <= pressure_times[-1] + 64 * np.finfo(float).eps
        pressure = np.interp(frame['time_s'], pressure_times, pressure_values)
        row = load_rows[step]
        assert int(row['step']) == step and abs(float(row['time_s']) - frame['time_s']) < 1e-12
        assert abs(float(row['pressure_pa']) - pressure) <= 1e-10
        assert np.allclose([float(row[k]) for k in ('resultant_x_n', 'resultant_y_n', 'resultant_z_n')], full_force.sum(axis=0) * pressure, rtol=0, atol=1e-14)
        external_force = full_force * pressure
    else:
        external_force = full_force * (min(frame['time_s'] / load['ramp_duration_s'], 1.0) if load else 0.0)
    residual = np.linalg.norm((passive_force + active_force + mass[:, None] * a - external_force)[~fixed])
    assert residual <= 2e-12, (step, residual)
    max_force_error = max(max_force_error, residual)
    kinetic = 0.5 * np.sum(mass[:, None] * v * v)
    ul = u.astype(ld)
    Fl = np.eye(3, dtype=ld) + np.einsum('nij,njk->nik', np.transpose(ul[cells[:, 1:]] - ul[cells[:, 0, None]], (0, 2, 1)), invl)
    Jl = np.einsum('ni,ni->n', Fl[:, 0, :], np.cross(Fl[:, 1, :], Fl[:, 2, :]))
    Il = (Fl * Fl).sum(axis=(1, 2))
    assert np.isfinite(Jl).all() and (Jl > 0).all()
    strain = np.sum(voll * (ld('.5') * ld(mu) * np.maximum(np.exp(-ld(2) / 3 * np.log(Jl)) * Il - 3, 0) + ld(bulk) * ((Jl - 1) - np.log1p(Jl - 1))))
    energy = kinetic + strain
    if step == 0:
        first_energy = energy
    else:
        row = diagnostics[step - 1]
        assert int(row['step']) == step and abs(float(row['time_s']) - frame['time_s']) < 1e-12
        logged_k, logged_s, logged_work = (float(row[k]) for k in ('kinetic_energy_j', 'passive_strain_energy_j', 'active_work_j'))
        work = -0.5 * np.sum((last_active + active_force) * (u - last_u))
        external_work = 0.5 * np.sum((last_external + external_force) * (u - last_u))
        logged_external = float(row.get('external_work_j', 0))
        assert close(external_work, logged_external, 1e-22, 1e-7), (step, external_work, logged_external)
        logged_energy = logged_k + logged_s
        logged_step_residual = float(row['energy_residual_j'])
        assert close(logged_energy - previous_logged_energy - logged_work - logged_external, logged_step_residual, 1e-20, 1e-7)
        scale = max(abs(previous_logged_energy), abs(logged_energy), abs(logged_work), abs(logged_external))
        assert abs(logged_step_residual) <= max(cfg['absolute_energy_residual_j'], cfg['relative_energy_residual'] * scale)
        assert float(row['free_residual_norm_n']) <= cfg['absolute_force_tolerance_n']
        previous_logged_energy = logged_energy
        assert close(kinetic, logged_k, 2e-20, 1e-7), (step, kinetic, logged_k)
        assert close(strain, logged_s, 2e-20, 1e-7), (step, strain, logged_s)
        assert close(work, logged_work, 1e-22, 1e-7), (step, work, logged_work)
        max_kinetic_error = max(max_kinetic_error, abs(kinetic - logged_k))
        max_strain_error = max(max_strain_error, abs(strain - logged_s))
        max_work_error = max(max_work_error, abs(work - logged_work))
        max_external_work_error = max(max_external_work_error, abs(external_work - logged_external))
        total_work += work
        total_external_work += external_work
    last_u, last_active, last_external, last_energy = u, active_force, external_force, energy
logged_residual = sum(float(row['energy_residual_j']) for row in diagnostics)
independent_residual = last_energy - first_energy - total_work - total_external_work
assert close(independent_residual, logged_residual, 4e-20, 1e-7), (independent_residual, logged_residual)
print('frames:', len(frames), 'independent max free residual N:', max_force_error)
print('NumPy longdouble decimal precision:', np.finfo(np.longdouble).precision)
print('max kinetic, passive strain, active-work, external-work absolute differences J:', max_kinetic_error, max_strain_error, max_work_error, max_external_work_error)
print('reassembled final energy J:', last_energy, 'total active work J:', total_work, 'total external work J:', total_external_work)
print('reassembled cumulative residual J:', independent_residual, 'logged residual J:', logged_residual)
print('all-frame independent energy checks passed')
