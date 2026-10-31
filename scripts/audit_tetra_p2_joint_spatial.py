#!/usr/bin/env python3
"""Compare joint fluid and solid refinement at finest reference nodes."""
import json
import math
import sys
from pathlib import Path

import numpy as np
from audit_tetra_p2_spatial_comparison import interpolate, reference_nodes


def solid_interpolate(initial, values, points):
    vertices = np.asarray(initial['solid_vertices'], dtype=float)
    cells = np.asarray(initial['solid_cells'], dtype=int)
    values = np.asarray(values, dtype=float)
    if values.shape != vertices.shape or not np.isfinite(values).all():
        raise ValueError('invalid structural field')
    inverses = [np.linalg.inv(np.column_stack((np.ones(4), vertices[cell]))) for cell in cells]
    result = []
    for point in np.asarray(points):
        candidates = []
        for cell, inverse in zip(cells, inverses):
            weights = np.r_[1., point] @ inverse
            if np.min(weights) >= -1e-9 and np.max(weights) <= 1. + 1e-9:
                candidates.append(weights @ values[cell])
        if not candidates:
            raise ValueError('reference point outside structural mesh')
        if any(np.max(np.abs(other - candidates[0])) > 1e-10 for other in candidates[1:]):
            raise ValueError('inconsistent structural interpolation')
        result.append(candidates[0])
    return np.asarray(result)


def solid_geometry(initial):
    vertices = np.asarray(initial['solid_vertices'], dtype=float)
    cells = np.asarray(initial['solid_cells'], dtype=int)
    if not np.isfinite(vertices).all():
        raise ValueError('nonfinite structural geometry')
    volume = sum(abs(np.linalg.det((vertices[cell[1:]] - vertices[cell[0]]))) / 6
                 for cell in cells)
    lower, upper = np.min(vertices, axis=0), np.max(vertices, axis=0)
    if not math.isclose(volume, float(np.prod(upper - lower)), rel_tol=1e-10, abs_tol=1e-20):
        raise ValueError('unexpected structural volume')
    fixed = {tuple(pair) for pair in initial['solid_fixed_dofs']}
    expected = {(i, axis) for i, point in enumerate(vertices)
                if abs(point[2] - upper[2]) < 1e-13 for axis in range(3)}
    if fixed != expected:
        raise ValueError('different structural clamp')
    return lower, upper


def audit(paths):
    if len(paths) != 3:
        raise ValueError('expected three cases')
    data = [json.loads(Path(path).read_text()) for path in paths]
    baseline = data[0]
    initial = baseline['initial']
    bounds = solid_geometry(initial)
    for case in data:
        current = case['initial']
        for key in ('topology', 'cardiac_elastance', 'fsi_relaxation', 'fsi_tolerances',
                    'limits', 'linear_solver', 'nonlinear_solver'):
            if case[key] != baseline[key]:
                raise ValueError('unmatched configuration: ' + key)
        for key in ('rho', 'mu', 'viscous_form', 'reference_circuit_volumes_m3', 'solid_material'):
            if current[key] != initial[key]:
                raise ValueError('unmatched input: ' + key)
        for key in ('enabled', 'minimum_dt_s', 'per_attempt'):
            if case['retry'][key] != baseline['retry'][key]:
                raise ValueError('unmatched retry configuration: ' + key)
        other_bounds = solid_geometry(current)
        if any(not np.allclose(a, b, rtol=0, atol=1e-13) for a, b in zip(bounds, other_bounds)):
            raise ValueError('unmatched structural domain')
        if np.any(np.asarray(current['body_force']) != 0) or not case['port_traction_offsets']['active']:
            raise ValueError('unsupported load')
        if (case['port_traction_offsets']['world_frame'] != baseline['port_traction_offsets']['world_frame']
                or case['pressure_boundary']['kinetic_traction'] != baseline['pressure_boundary']['kinetic_traction']):
            raise ValueError('unmatched pressure or traction convention')
        vertices = np.asarray(current['reference_vertices'])
        expected = {j for j, face in enumerate(current['boundary_faces'])
                    if np.all(np.abs(vertices[face['vertices'], 0]) < 1e-13)}
        if set(current['kinetic_pressure_faces']) != expected:
            raise ValueError('unexpected kinetic pressure faces')
        if len(case['steps']) != len(baseline['steps']) or any(
                not math.isclose(a[k], b[k], abs_tol=1e-13, rel_tol=0)
                for a, b in zip(case['steps'], baseline['steps']) for k in ('time_s', 'dt_s')):
            raise ValueError('unmatched time schedule')
    fluid_points = reference_nodes(data[-1]['initial'])
    pressure_points = data[-1]['initial']['reference_vertices']
    solid_points = data[-1]['initial']['solid_vertices']
    fields = {key: [] for key in ('velocity_m_s', 'pressure_pa', 'fluid_vertices_m',
                                  'solid_displacement_m', 'solid_velocity_m_s')}
    for case in data:
        i, f = case['initial'], case['final']
        u, _, _ = interpolate(i, f['fluid_velocity_m_s'], f['fluid_pressure_pa'], f['fluid_vertices_m'], fluid_points)
        _, pressure, position = interpolate(i, f['fluid_velocity_m_s'], f['fluid_pressure_pa'], f['fluid_vertices_m'], pressure_points)
        fields['velocity_m_s'].append(u)
        fields['pressure_pa'].append(pressure)
        fields['fluid_vertices_m'].append(position)
        for key in ('solid_displacement_m', 'solid_velocity_m_s'):
            fields[key].append(solid_interpolate(i, f[key], solid_points))
    differences = {key: [float(np.max(np.abs(values[j] - values[j + 1]))) for j in (0, 1)]
                   for key, values in fields.items()}
    if not all(math.isfinite(v) for values in differences.values() for v in values):
        raise ValueError('nonfinite comparison')
    return {'checks_passed': True, 'time_s': data[-1]['final']['time_s'],
            'fluid_cells': [len(d['initial']['cells']) for d in data],
            'solid_cells': [len(d['initial']['solid_cells']) for d in data],
            'successive_max_absolute_differences': differences,
            'scope': 'Fields sampled on finest reference nodes; current domains differ. Verify traction profiles independently. Sampled differences are not exact errors, convergence proof or clinical validation.'}


if __name__ == '__main__':
    result = audit(sys.argv[2:])
    Path(sys.argv[1]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('compared jointly refined fluid and solid fields')
