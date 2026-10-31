#!/usr/bin/env python3
"""Compare P2 fields on different meshes at shared reference coordinates."""
import json
import math
import sys
from pathlib import Path

import numpy as np

EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def reference_nodes(initial):
    vertices = np.asarray(initial['reference_vertices'], dtype=float)
    cells = np.asarray(initial['cells'], dtype=int)
    local_nodes = np.asarray(initial['cell_nodes'], dtype=int)
    nodes = np.full((len(initial['velocity']), 3), np.nan)
    for cell, local in zip(cells, local_nodes):
        points = np.vstack((vertices[cell], [(vertices[cell[a]] + vertices[cell[b]]) / 2
                                             for a, b in EDGES]))
        for index, point in zip(local, points):
            if np.isfinite(nodes[index]).all() and not np.allclose(nodes[index], point, rtol=0, atol=1e-13):
                raise ValueError('inconsistent reference P2 node')
            nodes[index] = point
    if not np.isfinite(nodes).all():
        raise ValueError('incomplete reference P2 nodes')
    return nodes


def interpolate(initial, velocity, pressure, current_vertices, points):
    vertices = np.asarray(initial['reference_vertices'], dtype=float)
    cells = np.asarray(initial['cells'], dtype=int)
    nodes = np.asarray(initial['cell_nodes'], dtype=int)
    velocity = np.asarray(velocity, dtype=float)
    pressure = np.asarray(pressure, dtype=float)
    current_vertices = np.asarray(current_vertices, dtype=float)
    matrices = [np.linalg.inv(np.column_stack((np.ones(4), vertices[cell]))) for cell in cells]
    result = []
    for point in np.asarray(points):
        candidates = []
        for cell, local, inverse in zip(cells, nodes, matrices):
            lam = np.r_[1., point] @ inverse
            if np.min(lam) < -1e-9 or np.max(lam) > 1. + 1e-9:
                continue
            phi = np.r_[lam * (2 * lam - 1), [4 * lam[a] * lam[b] for a, b in EDGES]]
            candidates.append((phi @ velocity[local], float(lam @ pressure[cell]),
                               lam @ current_vertices[cell]))
        if not candidates:
            raise ValueError('reference point outside coarse mesh')
        first = candidates[0]
        for other in candidates[1:]:
            if (np.max(np.abs(first[0] - other[0])) > 1e-9
                    or abs(first[1] - other[1]) > 1e-7
                    or np.max(np.abs(first[2] - other[2])) > 1e-12):
                raise ValueError('inconsistent interpolation across coarse elements')
        result.append(first)
    return (np.asarray([v for v, _, _ in result]), np.asarray([p for _, p, _ in result]),
            np.asarray([x for _, _, x in result]))


def audit(coarse_path, fine_path):
    coarse, fine = (json.loads(Path(p).read_text()) for p in (coarse_path, fine_path))
    ci, fi = coarse['initial'], fine['initial']
    for key in ('topology', 'cardiac_elastance', 'fsi_relaxation', 'fsi_tolerances',
                'limits', 'linear_solver', 'nonlinear_solver'):
        if coarse[key] != fine[key]:
            raise ValueError('unmatched configuration: ' + key)
    for key in ('enabled', 'minimum_dt_s', 'per_attempt'):
        if coarse['retry'][key] != fine['retry'][key]:
            raise ValueError('unmatched retry configuration: ' + key)
    for key in ('rho', 'mu', 'viscous_form', 'reference_circuit_volumes_m3',
                'solid_vertices', 'solid_cells', 'solid_fixed_dofs', 'solid_material'):
        if ci[key] != fi[key]:
            raise ValueError('unmatched input: ' + key)
    if (any(np.any(np.asarray(i['body_force']) != 0) for i in (ci, fi))
            or not all(d['port_traction_offsets']['active'] for d in (coarse, fine))
            or coarse['port_traction_offsets']['world_frame'] != fine['port_traction_offsets']['world_frame']
            or coarse['pressure_boundary']['kinetic_traction'] != fine['pressure_boundary']['kinetic_traction']):
        raise ValueError('unsupported or mismatched load')
    for case in (coarse, fine):
        i = case['initial']
        vertices = np.asarray(i['reference_vertices'])
        faces = i['boundary_faces']
        expected = {j for j, face in enumerate(faces)
                    if np.all(np.abs(vertices[face['vertices'], 0]) < 1e-13)}
        if set(i['kinetic_pressure_faces']) != expected:
            raise ValueError('kinetic pressure faces do not match inlet')
    a, b = coarse['steps'], fine['steps']
    if len(a) != len(b) or any(not math.isclose(x['time_s'], y['time_s'], abs_tol=1e-13, rel_tol=0)
                               or not math.isclose(x['dt_s'], y['dt_s'], abs_tol=1e-13, rel_tol=0)
                               for x, y in zip(a, b)):
        raise ValueError('unmatched time schedules')
    fine_nodes = reference_nodes(fi)
    cf, ff = coarse['final'], fine['final']
    coarse_u, _, _ = interpolate(ci, cf['fluid_velocity_m_s'], cf['fluid_pressure_pa'],
                                  cf['fluid_vertices_m'], fine_nodes)
    _, coarse_p, coarse_x = interpolate(ci, cf['fluid_velocity_m_s'], cf['fluid_pressure_pa'],
                                         cf['fluid_vertices_m'], fi['reference_vertices'])
    differences = {
        'velocity_max_abs_m_s': float(np.max(np.abs(coarse_u - np.asarray(ff['fluid_velocity_m_s'])))),
        'pressure_max_abs_pa': float(np.max(np.abs(coarse_p - np.asarray(ff['fluid_pressure_pa'])))),
        'deformed_vertex_max_abs_m': float(np.max(np.abs(coarse_x - np.asarray(ff['fluid_vertices_m'])))),
    }
    for key in ('solid_displacement_m', 'solid_velocity_m_s', 'circuit_volumes_m3', 'circuit_pressures_pa'):
        x, y = np.asarray(cf[key]), np.asarray(ff[key])
        if x.shape != y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
            raise ValueError('invalid field: ' + key)
        differences[key + '_max_abs'] = float(np.max(np.abs(x - y)))
    if not all(math.isfinite(x) for x in differences.values()):
        raise ValueError('nonfinite comparison')
    return {'checks_passed': True, 'time_s': ff['time_s'], 'differences': differences,
            'coarse': {'cells': len(ci['cells']), 'velocity_nodes': len(ci['velocity'])},
            'fine': {'cells': len(fi['cells']), 'velocity_nodes': len(fi['velocity'])},
            'scope': 'P2 velocity and P1 pressure interpolated at fine reference nodes; deformed meshes differ. Verify the prescribed port-traction profiles independently. Pairwise differences are not exact errors, a convergence proof or clinical validation.'}


if __name__ == '__main__':
    result = audit(sys.argv[1], sys.argv[2])
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('compared fields at shared reference coordinates')
