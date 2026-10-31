#!/usr/bin/env python3
"""Reconstruct energy and ALE convection from explicitly provisional trace frames."""
import json
import math
import sys
import tempfile
from pathlib import Path

import numpy as np
from audit_tetra_oseen_volume import quadrature
from audit_tetra_p2 import basis
from audit_tetra_p2_coupled_energy import audit as energy_audit
from audit_tetra_p2_duct import edge_map, face_rule


def mesh_velocity(frame, cells, nodes):
    vertices = np.asarray(frame['mesh_vertex_velocity_m_s'])
    result = np.full_like(np.asarray(frame['velocity_m_s']), np.nan)
    result[:len(vertices)] = vertices
    for cell, local in zip(cells, nodes):
        for q, (a, b) in enumerate(((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))):
            result[local[4 + q]] = (vertices[cell[a]] + vertices[cell[b]]) / 2
    if not np.isfinite(result).all():
        raise ValueError('incomplete mesh velocity')
    return result


def convection_decomposition(meta, frame, order):
    xyz = np.asarray(frame['vertices_m'])
    cells = np.asarray(meta['cells'])
    nodes = np.asarray(meta['cell_nodes'])
    velocity = np.asarray(frame['velocity_m_s'])
    mesh_w = mesh_velocity(frame, cells, nodes)
    density = meta['rho']
    lam, weight = quadrature(order)
    fluid_divergence = 0.
    mesh_divergence = 0.
    for ids, local in zip(cells, nodes):
        matrix = np.column_stack((np.ones(4), xyz[ids]))
        volume = abs(np.linalg.det(matrix)) / 6
        gradients = np.linalg.inv(matrix)[1:, :].T
        shape, grad = basis(lam, gradients)
        u = shape @ velocity[local]
        gu = np.einsum('ik,qij->qkj', velocity[local], grad)
        gw = np.einsum('ik,qij->qkj', mesh_w[local], grad)
        kinetic_weight = 0.5 * density * volume * weight * np.sum(u*u, axis=1)
        fluid_divergence += np.dot(kinetic_weight, np.trace(gu, axis1=1, axis2=2))
        mesh_divergence += np.dot(kinetic_weight, np.trace(gw, axis1=1, axis2=2))
    fshape, fweight = face_rule(order)
    edges = edge_map(cells, nodes)
    selected = set(meta['traction_faces'])
    faces = []
    for index, face in enumerate(meta['boundary_faces']):
        vertices = face['vertices']
        local = [*vertices, *[edges[tuple(sorted((vertices[a], vertices[b])))]
                             for a, b in ((0, 1), (0, 2), (1, 2))]]
        points = xyz[vertices]
        cross = np.cross(points[1]-points[0], points[2]-points[0])
        area = np.linalg.norm(cross) / 2
        normal = cross / (2 * area)
        if area <= 0 or np.dot(normal, face['normal']) <= 0:
            raise ValueError('invalid face orientation')
        u = fshape @ velocity[local]
        w = fshape @ mesh_w[local]
        normal_velocity = (u-w) @ normal
        density_flux = 0.5 * density * np.sum(u*u, axis=1) * normal_velocity
        factor = area * fweight
        outward = float(np.dot(factor, np.maximum(density_flux, 0)))
        inward = float(np.dot(factor, np.minimum(density_flux, 0)))
        faces.append({'face': index, 'traction': index in selected,
                      'normal_x': float(normal[0]), 'outward_power_w': outward,
                      'inward_power_w': inward, 'signed_power_w': outward + inward})
    surface = sum(f['signed_power_w'] for f in faces)
    correction = fluid_divergence - mesh_divergence
    return {'surface_power_w': surface, 'fluid_divergence_correction_w': float(fluid_divergence),
            'mesh_divergence_correction_w': float(mesh_divergence),
            'divergence_correction_w': float(correction),
            'reconstructed_convection_power_w': float(surface - correction), 'faces': faces}


def audit(log_path, control_path=None):
    lines = Path(log_path).read_text().splitlines()
    def records(prefix):
        return [json.loads(x[len(prefix):]) for x in lines if x.startswith(prefix)]
    meshes = records('provisional mesh ')
    frames = records('provisional frame ')
    energy = records('provisional energy ')
    if len(meshes) != 1 or len(frames) < 2 or len(frames) != len(energy):
        raise ValueError('incomplete trace')
    meta = meshes[0]
    if meta['time_scheme'] != 'backward_euler':
        raise ValueError('unsupported time scheme')
    for index, (frame, report) in enumerate(zip(frames, energy), 1):
        if frame['step'] != index or report['step'] != index or frame['time_s'] != report['time_s'] or frame['dt_s'] != report['dt_s']:
            raise ValueError('trace step mismatch')
    if control_path:
        control = json.loads(Path(control_path).read_text())
        initial = control['initial']
        for key in ('cells', 'cell_nodes', 'traction_faces', 'rho', 'mu', 'viscous_form', 'body_force'):
            if meta[key] != initial[key]:
                raise ValueError('trace metadata differs from completed control: ' + key)
        if meta.get('kinetic_pressure_faces', []) != initial.get('kinetic_pressure_faces', []):
            raise ValueError('trace pressure convention mismatch')
        history = control['wall_shear']['history_frames'][1:]
        if len(history) != len(frames):
            raise ValueError('control frame count')
        for frame, stored in zip(frames, history):
            for key in ('time_s', 'vertices_m', 'velocity_m_s', 'mesh_vertex_velocity_m_s', 'pressure_pa',
                        'momentum_residual_n', 'port_pressure_pa', 'port_traction_offsets_pa'):
                if frame[key] != stored[key]:
                    raise ValueError('trace differs from completed control: ' + key)
    # The first frame supplies the prior state; all later frames have a full
    # observed predecessor and can be audited without inventing initial data.
    steps = [{'time_s': r['time_s'], 'dt_s': r['dt_s'],
              'port_relative_volumes_m3': r['port_relative_volumes_m3'], 'port_pressures_pa': r['port_pressures_pa']}
             for r in energy[1:]]
    synthetic = {'initial': meta, 'steps': steps, 'wall_shear': {'history_frames': frames}}
    with tempfile.TemporaryDirectory(prefix='heart-trace-audit-') as tmp:
        run_path = Path(tmp) / 'run.json'
        report_path = Path(tmp) / 'energy.log'
        run_path.write_text(json.dumps(synthetic, allow_nan=False))
        report_path.write_text(''.join('provisional energy ' + json.dumps(dict(r, step=i), allow_nan=False) + '\n'
                                       for i, r in enumerate(energy[1:], 1)))
        fluid = energy_audit(run_path, report_path)
    rows = []
    maximum_identity_error = 0.
    maximum_signed_quadrature_error = 0.
    maximum_split_quadrature_error = 0.
    for frame, report in zip(frames[1:], energy[1:]):
        coarse = convection_decomposition(meta, frame, 6)
        fine = convection_decomposition(meta, frame, 12)
        expected = report['convection_power_w']
        actual = fine['reconstructed_convection_power_w']
        if not math.isclose(actual, expected, rel_tol=2e-8, abs_tol=1e-12):
            raise ValueError(f'convection identity mismatch at {frame["time_s"]}: {actual} vs {expected}')
        maximum_identity_error = max(maximum_identity_error, abs(actual - expected))
        maximum_signed_quadrature_error = max(maximum_signed_quadrature_error,
                                               abs(coarse['surface_power_w'] - fine['surface_power_w']))
        maximum_split_quadrature_error = max(maximum_split_quadrature_error,
            sum(abs(a['inward_power_w'] - b['inward_power_w']) for a, b in zip(coarse['faces'], fine['faces'])))
        rows.append({'time_s': frame['time_s'], 'convection_power_w': expected, **fine})
    return {'checks_passed': True, 'control_matched': bool(control_path), 'provisional_frames': len(frames),
            'audited_energy_steps': fluid['steps'], 'maximum_energy_errors': fluid['maximum_absolute_errors'],
            'maximum_convection_identity_error_w': maximum_identity_error,
            'maximum_signed_surface_quadrature_difference_w': maximum_signed_quadrature_error,
            'maximum_inward_split_quadrature_difference_w': maximum_split_quadrature_error,
            'rows': rows,
            'scope': 'Provisional backward-Euler synthetic states. Face inflow/outflow partitions use finite quadrature across possible sign changes and are approximate; this is not continuum or clinical validation.'}


if __name__ == '__main__':
    result = audit(sys.argv[1], sys.argv[3] if len(sys.argv) > 3 else None)
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('audited', result['audited_energy_steps'], 'provisional trace steps')
