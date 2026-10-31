#!/usr/bin/env python3
"""Reconstruct momentum on provisional backward-Euler trace frames."""
import json
import math
import sys
from pathlib import Path

import numpy as np
from audit_tetra_p2_duct import edge_map
from audit_tetra_p2_reaction import integrate
from audit_tetra_p2_trace_energy import mesh_velocity


def audit(path):
    lines = Path(path).read_text().splitlines()
    def records(prefix):
        return [json.loads(line[len(prefix):]) for line in lines if line.startswith(prefix)]
    meshes = records('provisional mesh ')
    frames = records('provisional frame ')
    if len(meshes) != 1 or len(frames) < 2:
        raise ValueError('incomplete provisional trace')
    meta = meshes[0]
    if meta['time_scheme'] != 'backward_euler':
        raise ValueError('unsupported time scheme')
    cells, nodes = np.asarray(meta['cells']), np.asarray(meta['cell_nodes'])
    edges = edge_map(cells, nodes)
    selected = set(meta['traction_faces'])
    fixed = set()
    for index, face in enumerate(meta['boundary_faces']):
        if index not in selected:
            v = face['vertices']
            fixed.update(v)
            fixed.update(edges[tuple(sorted((v[a], v[b])))] for a, b in ((0, 1), (0, 2), (1, 2)))
    maximum_error = 0.
    maximum_free = 0.
    maximum_quadrature = 0.
    rows = []
    for ordinal, (previous, frame) in enumerate(zip(frames, frames[1:]), 2):
        if frame['step'] != ordinal or not math.isclose(previous['time_s'] + frame['dt_s'], frame['time_s'], rel_tol=0, abs_tol=1e-13):
            raise ValueError('trace time or sequence mismatch')
        xyz = np.asarray(frame['vertices_m'])
        velocity = np.asarray(frame['velocity_m_s'])
        mesh_w = mesh_velocity(frame, cells, nodes)
        faces = []
        for face in meta['boundary_faces']:
            vertices = face['vertices']
            points = xyz[vertices]
            cross = np.cross(points[1]-points[0], points[2]-points[0])
            area = np.linalg.norm(cross) / 2
            normal = cross / (2*area)
            if area <= 0 or np.dot(normal, face['normal']) <= 0:
                raise ValueError('invalid face geometry')
            faces.append({'vertices': vertices, 'area': float(area), 'normal': normal.tolist()})
        selected_faces = meta['traction_faces']
        offsets = np.asarray(frame['port_traction_offsets_pa'])
        pressures = np.asarray(frame['port_pressure_pa'])
        if offsets.shape != (len(selected_faces), 6, 3) or pressures.shape != (len(selected_faces),):
            raise ValueError('invalid port traction data')
        traction = [offsets[i] - pressures[i] * np.asarray(faces[face]['normal'])
                    for i, face in enumerate(selected_faces)]
        data = {'vertices': xyz, 'cells': cells, 'cell_nodes': nodes, 'velocity': velocity,
                'initial_velocity': previous['velocity_m_s'], 'mesh_velocity': mesh_w,
                'body_force': meta['body_force'], 'pressure': frame['pressure_pa'],
                'rho': meta['rho'], 'mu': meta['mu'], 'dt': frame['dt_s'],
                'viscous_form': meta['viscous_form'], 'boundary_faces': faces,
                'traction_faces': selected_faces, 'traction': traction,
                'kinetic_pressure_faces': meta.get('kinetic_pressure_faces', [])}
        low, _ = integrate(data, 6, mode='nonlinear')
        high, _ = integrate(data, 8, mode='nonlinear')
        reported = np.asarray(frame['momentum_residual_n'])
        if high.shape != reported.shape or not np.isfinite(high).all():
            raise ValueError('invalid momentum reconstruction')
        free = np.ones(len(high), dtype=bool)
        free[list(fixed)] = False
        error = float(np.max(np.abs(high - reported)))
        free_residual = float(np.max(np.abs(high[free])))
        quadrature = float(np.max(np.abs(high - low)))
        if error > 1e-13 or quadrature > 1e-13:
            raise ValueError(f'momentum reconstruction mismatch at {frame["time_s"]}: {error}, {quadrature}')
        maximum_error = max(maximum_error, error)
        maximum_free = max(maximum_free, free_residual)
        maximum_quadrature = max(maximum_quadrature, quadrature)
        rows.append({'time_s': frame['time_s'], 'maximum_free_momentum_residual_n': free_residual,
                     'momentum_reconstruction_error_n': error})
    return {'checks_passed': True, 'provisional_frames': len(frames), 'audited_steps': len(rows),
            'maximum_momentum_reconstruction_error_n': maximum_error,
            'maximum_free_momentum_residual_n': maximum_free,
            'maximum_quadrature_difference_n': maximum_quadrature, 'rows': rows,
            'scope': 'Independent momentum reconstruction of saved provisional synthetic states; the first frame lacks a saved predecessor and failed runs have no committed trajectory.'}


if __name__ == '__main__':
    result = audit(sys.argv[1])
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('audited', result['audited_steps'], 'provisional momentum states')
