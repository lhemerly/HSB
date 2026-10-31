#!/usr/bin/env python3
"""Independently reconstruct the provisional ALE fluid energy ledger."""
import json
import math
import sys
from pathlib import Path

import numpy as np
from audit_tetra_p2_duct import edge_map
from audit_tetra_p2_reaction import integrate_energy

FIELDS = {
    'old_kinetic_on_current_mesh_j': 'old_fluid_kinetic_mapped',
    'new_kinetic_j': 'new_fluid_kinetic',
    'backward_euler_dissipation_j': 'backward_euler_dissipation',
    'viscous_power_w': 'viscous_power',
    'convection_power_w': 'convection_power',
    'pressure_power_w': 'pressure_power',
    'body_force_power_w': 'body_force_power',
    'traction_power_w': 'traction_power',
    'momentum_residual_power_w': 'momentum_residual_power',
    'fluid_energy_residual_j': 'fluid_balance_residual',
}


def audit(run_path, log_path):
    run = json.loads(Path(run_path).read_text())
    initial = run['initial']
    frames = run['wall_shear']['history_frames']
    steps = run['steps']
    reports = [json.loads(line.removeprefix('provisional energy '))
               for line in Path(log_path).read_text().splitlines()
               if line.startswith('provisional energy ')]
    if len(frames) != len(steps) + 1 or len(reports) != len(steps) or not steps:
        raise ValueError('missing energy records or state frames')
    cells = np.asarray(initial['cells'])
    nodes = np.asarray(initial['cell_nodes'])
    edges = edge_map(cells, nodes)
    selected = initial['traction_faces']
    errors = {key: 0. for key in FIELDS}
    quadrature_difference = {key: 0. for key in FIELDS}
    diagnostics = []
    for index, (previous, frame, step, report) in enumerate(zip(frames, frames[1:], steps, reports), 1):
        if report['step'] != index or report['time_s'] != step['time_s'] or report['dt_s'] != step['dt_s']:
            raise ValueError('progress time or step mismatch')
        if report['port_relative_volumes_m3'] != step['port_relative_volumes_m3'] or report['port_pressures_pa'] != step['port_pressures_pa']:
            raise ValueError('port record mismatch')
        xyz = np.asarray(frame['vertices_m'])
        vertex_w = np.asarray(frame['mesh_vertex_velocity_m_s'])
        velocity = np.asarray(frame['velocity_m_s'])
        mesh_w = np.full_like(velocity, np.nan)
        mesh_w[:len(vertex_w)] = vertex_w
        for cell, local in zip(cells, nodes):
            for q, (a, b) in enumerate(((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))):
                mesh_w[local[4 + q]] = (vertex_w[cell[a]] + vertex_w[cell[b]]) / 2
        if not np.isfinite(mesh_w).all():
            raise ValueError('incomplete quadratic mesh velocity')
        faces = []
        for face in initial['boundary_faces']:
            vertices = face['vertices']
            x = xyz[vertices]
            cross = np.cross(x[1] - x[0], x[2] - x[0])
            area = np.linalg.norm(cross) / 2
            normal = cross / (2 * area)
            if area <= 0 or np.dot(normal, face['normal']) <= 0:
                raise ValueError('invalid boundary face')
            faces.append({'vertices': vertices, 'area': float(area), 'normal': normal.tolist()})
        offsets = np.asarray(frame['port_traction_offsets_pa'])
        pressure = np.asarray(frame['port_pressure_pa'])
        if offsets.shape != (len(selected), 6, 3) or pressure.shape != (len(selected),):
            raise ValueError('invalid port traction data')
        traction = [offsets[i] - pressure[i] * np.asarray(faces[face]['normal'])
                    for i, face in enumerate(selected)]
        data = {'vertices': xyz, 'old_vertices': previous['vertices_m'], 'cells': cells,
                'cell_nodes': nodes, 'velocity': velocity, 'initial_velocity': previous['velocity_m_s'],
                'mesh_velocity': mesh_w, 'body_force': initial['body_force'], 'pressure': frame['pressure_pa'],
                'momentum_residual_n': frame['momentum_residual_n'], 'rho': initial['rho'], 'mu': initial['mu'],
                'dt': step['dt_s'], 'viscous_form': initial['viscous_form'], 'boundary_faces': faces,
                'traction_faces': selected, 'traction': traction,
                'kinetic_pressure_faces': initial.get('kinetic_pressure_faces', [])}
        coarse = integrate_energy(data, 6)
        fine = integrate_energy(data, 8)
        for logged, reconstructed in FIELDS.items():
            actual = report[logged]
            expected = fine[reconstructed]
            if not math.isfinite(actual) or not math.isfinite(expected):
                raise ValueError('nonfinite energy value')
            # Absolute floors distinguish joules from watts; relative tolerance
            # allows independent quadrature and summation order.
            absolute = 1e-18 if logged.endswith('_j') else 1e-14
            if not math.isclose(actual, expected, rel_tol=1e-8, abs_tol=absolute):
                raise ValueError(f'energy mismatch {index} {logged}: {actual} versus {expected}')
            errors[logged] = max(errors[logged], abs(actual - expected))
            quadrature_difference[logged] = max(quadrature_difference[logged], abs(coarse[reconstructed] - expected))
        diagnostics.append({'time_s': step['time_s'], 'new_kinetic_j': fine['new_fluid_kinetic'],
                            'convection_power_w': fine['convection_power'], 'viscous_power_w': fine['viscous_power'],
                            'traction_power_w': fine['traction_power'], 'port_relative_volumes_m3': step['port_relative_volumes_m3']})
    return {'checks_passed': True, 'steps': len(steps), 'maximum_absolute_errors': errors,
            'maximum_quadrature_differences': quadrature_difference, 'diagnostics': diagnostics,
            'scope': 'Independent quadrature of the reported backward-Euler synthetic fluid ledger; this is not a continuum or clinical energy validation.'}


if __name__ == '__main__':
    result = audit(sys.argv[1], sys.argv[2])
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('audited', result['steps'], 'coupled energy records')
