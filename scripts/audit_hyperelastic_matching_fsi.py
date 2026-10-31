#!/usr/bin/env python3
"""Independently audit structural and P2 transfer ledgers in an FSI trace."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def vector(value, shape):
    array = np.asarray(value, dtype=float)
    if array.shape != shape or not np.isfinite(array).all():
        raise ValueError('nonfinite or malformed vector field')
    return array


def interface_operator(faces, fluid_n, solid_n):
    rows, edges = {}, {}
    for face in faces:
        nodes = face['fluid_nodes']
        solid = face['solid_vertices']
        weights = vector(face['weights'], (3, 3))
        if len(nodes) != 6 or len(solid) != 3 or min(nodes) < 0 or max(nodes) >= fluid_n or min(solid) < 0 or max(solid) >= solid_n:
            raise ValueError('invalid interface map indices')
        if np.any(weights < -1e-12) or np.any(weights > 1 + 1e-12) or np.max(np.abs(weights.sum(axis=1) - 1)) > 1e-12:
            raise ValueError('invalid interface map weights')
        for i, node in enumerate(nodes[:3]):
            row = np.zeros(solid_n)
            for j, vertex in enumerate(solid):
                row[vertex] += weights[i, j]
            if node in rows and not np.allclose(rows[node], row, rtol=0, atol=1e-12):
                raise ValueError('inconsistent shared interface vertex')
            rows[node] = row
        for node, (a, b) in zip(nodes[3:], ((0, 1), (0, 2), (1, 2))):
            pair = tuple(sorted((nodes[a], nodes[b])))
            if node in edges and edges[node] != pair:
                raise ValueError('inconsistent interface edge')
            edges[node] = pair
    if not rows or not edges or any(a not in rows or b not in rows for a, b in edges.values()):
        raise ValueError('incomplete interface')
    return rows, edges


def transfer(residual, rows, edges, solid_n):
    forces = {node: -residual[node].copy() for node in rows}
    for node, (a, b) in edges.items():
        forces[a] -= 0.5 * residual[node]
        forces[b] -= 0.5 * residual[node]
    result = np.zeros((solid_n, 3))
    for node, row in rows.items():
        result += row[:, None] * forces[node]
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('trace', type=Path)
    p.add_argument('new_audit', type=Path)
    args = p.parse_args()
    raw = args.trace.read_bytes()
    data = json.loads(raw)
    nonlinear = data.get('schema') == 'heart-hyperelastic-nonlinear-sequence-fsi-v1'
    if data.get('schema') not in ('heart-hyperelastic-matching-fsi-v1', 'heart-hyperelastic-nonlinear-sequence-fsi-v1') or data.get('completed') is not True:
        raise ValueError('trace incomplete')
    points = np.asarray(data['solid_points'], dtype=float)
    cells = np.asarray(data['solid_cells'], dtype=np.int64)
    if points.ndim != 2 or points.shape[1] != 3 or cells.ndim != 2 or cells.shape[1] != 4:
        raise ValueError('mesh shape')
    if not np.isfinite(points).all() or np.any(cells < 0) or np.any(cells >= len(points)):
        raise ValueError('mesh data')
    fluid_n, n = data['fluid_nodes'], len(points)
    rows, edges = interface_operator(data['interface_faces'], fluid_n, n)
    matrix = np.transpose(points[cells[:, 1:]] - points[cells[:, :1]], (0, 2, 1))
    determinant = np.linalg.det(matrix)
    if np.any(np.abs(determinant) < 1e-15):
        raise ValueError('degenerate reference tetrahedron')
    inverse = np.linalg.inv(matrix)
    gradients = np.concatenate((-inverse.sum(axis=1, keepdims=True), inverse), axis=1)
    volume = np.abs(determinant) / 6
    mass = np.zeros(n)
    for a in range(4):
        np.add.at(mass, cells[:, a], data['density_kg_m3'] * volume / 4)
    saved_mass = vector(data['lumped_mass_kg'], (n,))
    max_mass_error = float(np.max(np.abs(mass - saved_mass)))
    if max_mass_error > 1e-10 or np.any(mass <= 0):
        raise ValueError('mass mismatch')
    fixed = np.zeros((n, 3), dtype=bool)
    for vertex, axis in data['fixed_dofs']:
        if vertex >= n or axis >= 3 or vertex < 0 or axis < 0 or fixed[vertex, axis]:
            raise ValueError('fixed degree of freedom')
        fixed[vertex, axis] = True
    e, nu = data['young_modulus_pa'], data['poisson_ratio']
    mu, bulk = e / (2 * (1 + nu)), e / (3 * (1 - 2 * nu))
    dt = data['dt_s']
    if dt != 0.01 or e != 1000.0 or nu != 0.3 or data['density_kg_m3'] != 1000.0:
        raise ValueError('unexpected fixed parameters')
    expected_schemes = {'backward_euler'} if nonlinear else {'backward_euler', 'midpoint'}
    if {run['scheme'] for run in data['runs']} != expected_schemes or len(data['runs']) != len(expected_schemes):
        raise ValueError('time schemes')
    results = []
    for run in data['runs']:
        if len(run['steps']) != (5 if nonlinear else 2) or (nonlinear and run.get('fluid_mode') != 'nonlinear'):
            raise ValueError('step count')
        old_u = np.zeros((n, 3)); old_v = np.zeros((n, 3)); old_a = np.zeros((n, 3))
        old_endpoint = np.zeros((fluid_n, 3))
        old_force = np.zeros((n, 3)); old_fluid_velocity = np.zeros((fluid_n, 3)); old_fluid_pressure = None
        for index, step in enumerate(run['steps']):
            u, v, a, force = (vector(step[name], (n, 3)) for name in ('displacement_m','velocity_m_s','acceleration_m_s2','force_n'))
            stage = vector(step['fluid_stage_momentum_residual_n'], (fluid_n, 3))
            endpoint = vector(step['fluid_endpoint_momentum_residual_n'], (fluid_n, 3))
            velocity = vector(step['fluid_velocity_m_s'], (fluid_n, 3))
            pressure = np.asarray(step['fluid_pressure_pa'], dtype=float)
            if pressure.ndim != 1 or not np.isfinite(pressure).all() or not np.isfinite(step['time_s']):
                raise ValueError('fluid or time data')
            if nonlinear:
                if old_fluid_pressure is None:
                    old_fluid_pressure = np.zeros_like(pressure)
                links = (('old_fluid_velocity_m_s', old_fluid_velocity), ('old_fluid_pressure_pa', old_fluid_pressure),
                         ('old_fluid_momentum_residual_n', old_endpoint), ('old_solid_displacement_m', old_u),
                         ('old_solid_velocity_m_s', old_v), ('old_solid_acceleration_m_s2', old_a), ('old_solid_force_n', old_force))
                if (type(step.get('fluid_solves')) is not int or step['fluid_solves'] <= 1
                        or any(not np.array_equal(vector(step[key], expected.shape), expected) for key, expected in links)):
                    raise ValueError('nonlinear state continuity or solve count')
            f = np.eye(3) + np.einsum('nai,naj->nij', u[cells[:, 1:]] - u[cells[:, :1]], inverse)
            j = np.linalg.det(f)
            if np.any(j <= 0):
                raise ValueError('inverted solid')
            q = np.transpose(np.linalg.inv(f), (0, 2, 1))
            invariant = np.sum(f*f, axis=(1, 2))
            stress = mu*j[:, None, None]**(-2/3)*(f - invariant[:, None, None]*q/3)
            stress += bulk*(j-1)[:, None, None]*q
            internal = np.zeros((n, 3))
            for k in range(4):
                np.add.at(internal, cells[:, k], volume[:, None]*np.einsum('nij,nj->ni', stress, gradients[:, k]))
            residual = force - internal - mass[:, None]*a
            free_residual = float(np.linalg.norm(residual[~fixed]))
            stage_load = transfer(stage, rows, edges, n)
            old_load = transfer(old_endpoint, rows, edges, n)
            expected_force = 2*stage_load - old_load if run['scheme'] == 'midpoint' else stage_load
            transfer_error = float(np.max(np.abs(expected_force - force)))
            displacement_residual = float(np.max(np.abs(u - old_u - dt*old_v - 0.25*dt*dt*(old_a+a))))
            velocity_residual = float(np.max(np.abs(v - old_v - 0.5*dt*(old_a+a))))
            fixed_error = float(max(np.max(np.abs(u[fixed])), np.max(np.abs(v[fixed])), np.max(np.abs(a[fixed]))))
            force_size = float(np.max(np.abs(force)))
            displacement_size = float(np.max(np.abs(u)))
            fluid_size = float(np.max(np.abs(velocity)))
            diagnostics = [step[k] for k in ('displacement_residual_m','old_force_residual_n',
                'solid_energy_residual_j','interface_power_residual_w','energy_balance_residual_j','minimum_mesh_jacobian_ratio')]
            if (abs(step['time_s'] - (index+1)*dt) > 1e-13 or not np.isfinite(diagnostics).all()
                    or step['minimum_mesh_jacobian_ratio'] <= 0 or fixed_error != 0
                    or free_residual >= 1e-7 or transfer_error >= 1e-8
                    or displacement_residual >= 1e-12 or velocity_residual >= 1e-10
                    or force_size <= 1e-12 or displacement_size <= 1e-12 or fluid_size <= 1e-12):
                raise ValueError('independent finite-strain FSI audit failed')
            results.append({'scheme':run['scheme'],'step':index+1,'free_equilibrium_residual_n':free_residual,
                'maximum_transferred_force_error_n':transfer_error,'maximum_newmark_displacement_residual_m':displacement_residual,
                'maximum_newmark_velocity_residual_m_s':velocity_residual,'maximum_solid_force_n':force_size,
                'maximum_displacement_m':displacement_size,'maximum_fluid_velocity_m_s':fluid_size,
                'minimum_solid_jacobian':float(j.min()),'coupled_energy_residual_j':step['energy_balance_residual_j']})
            old_u, old_v, old_a, old_endpoint = u, v, a, endpoint
            old_force, old_fluid_velocity, old_fluid_pressure = force, velocity, pressure
    report = {'schema':'heart-hyperelastic-matching-fsi-audit-v1','trace_sha256':hashlib.sha256(raw).hexdigest(),
              'solid_points':n,'solid_cells':len(cells),'interface_vertices':len(rows),'interface_edges':len(edges),
              'maximum_mass_difference_kg':max_mass_error,'steps':results,'all_checks_passed':True,
              'external_solver_comparison':False,'clinical_validation':False}
    if nonlinear:
        report['fluid_mode'] = 'nonlinear'
        report['scope'] = 'Solid equations, interface force transfer, Newmark kinematics and recorded state links; fluid momentum is not independently reassembled.'
    with args.new_audit.open('x') as out:
        json.dump(report, out, indent=2, sort_keys=True, allow_nan=False)
        out.write('\n')


if __name__ == '__main__':
    main()
