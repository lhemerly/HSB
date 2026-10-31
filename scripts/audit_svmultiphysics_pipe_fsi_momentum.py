#!/usr/bin/env python3
"""Independently integrate P2 ALE momentum and P1 continuity on a pipe trace."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_svmultiphysics_pipe_tetra import read_output
from audit_tetra_oseen_volume import quadrature
from audit_tetra_p2_duct import face_rule

EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def velocity_nodes(cells, vertex_count):
    edges, local = {}, np.empty((len(cells), 10), dtype=np.int64)
    local[:, :4] = cells
    for i, cell in enumerate(cells):
        for j, (a, b) in enumerate(EDGES):
            key = tuple(sorted((int(cell[a]), int(cell[b]))))
            if key not in edges:
                edges[key] = vertex_count + len(edges)
            local[i, 4+j] = edges[key]
    return local, edges


def assemble_volume(points, cells, nodes, velocity, old_velocity, mesh_velocity,
                    pressure, rho, mu, dt, mode, order, batch_size=64):
    """Duffy-Gauss integration in bounded batches; return momentum, scales and weak divergence."""
    if mode not in ('stokes', 'nonlinear'):
        raise ValueError('unsupported fluid mode')
    lam, quadrature_weights = quadrature(order)
    phi = np.empty((len(lam), 10))
    phi[:, :4] = lam * (2*lam-1)
    for i, (a, b) in enumerate(EDGES):
        phi[:, 4+i] = 4*lam[:, a]*lam[:, b]
    residual = np.zeros_like(velocity, dtype=float)
    scale = np.zeros_like(velocity, dtype=float)
    weak = np.zeros(len(points))
    for begin in range(0, len(cells), batch_size):
        c = cells[begin:begin+batch_size]
        local = nodes[begin:begin+batch_size]
        x = points[c]
        matrix = np.concatenate((np.ones((len(c), 4, 1)), x), axis=2)
        determinant = np.linalg.det(matrix)
        if not np.isfinite(determinant).all() or np.any(determinant <= 0):
            raise ValueError('nonpositive endpoint tetrahedron')
        gradients = np.transpose(np.linalg.inv(matrix)[:, 1:, :], (0, 2, 1))
        grad = np.empty((len(c), len(lam), 10, 3))
        grad[:, :, :4, :] = (4*lam[None, :, :, None]-1)*gradients[:, None, :, :]
        for i, (a, b) in enumerate(EDGES):
            grad[:, :, 4+i, :] = 4*(lam[None, :, a, None]*gradients[:, None, b, :]
                                      + lam[None, :, b, None]*gradients[:, None, a, :])
        weight = (determinant/6)[:, None]*quadrature_weights[None, :]
        current = np.einsum('qi,bik->bqk', phi, velocity[local])
        old = np.einsum('qi,bik->bqk', phi, old_velocity[local])
        mesh = np.einsum('qi,bik->bqk', phi, mesh_velocity[local])
        gradient_u = np.einsum('bik,bqij->bqkj', velocity[local], grad)
        advector = current-mesh if mode == 'nonlinear' else -mesh
        convection = np.einsum('bqkj,bqj->bqk', gradient_u, advector)
        momentum = rho*((current-old)/dt + convection)
        transient = np.einsum('qi,bqk->bik', phi, weight[:, :, None]*momentum)
        viscous = mu*np.einsum('bqij,bqkj->bik', grad, weight[:, :, None, None]*gradient_u)
        viscous += mu*np.einsum('bqia,bqak->bik', grad, weight[:, :, None, None]*gradient_u)
        qpressure = np.einsum('qi,bi->bq', lam, pressure[c])
        pressure_term = -np.einsum('bq,bqij->bij', weight*qpressure, grad)
        divergence = np.trace(gradient_u, axis1=2, axis2=3)
        continuity = np.einsum('qi,bq->bi', lam, weight*divergence)
        np.add.at(residual, local, transient+viscous+pressure_term)
        np.add.at(scale, local, np.abs(transient)+np.abs(viscous)+np.abs(pressure_term))
        np.add.at(weak, c, continuity)
    return residual, scale, weak


def boundaries(points, cells, edges, tags, residual, scale, *, backflow_faces=None,
               velocity=None, mesh_velocity=None, order=4):
    counts, opposite = Counter(), {}
    for a, b, c, d in cells:
        for face, other in (((a, b, c), d), ((a, b, d), c), ((a, c, d), b), ((b, c, d), a)):
            key = tuple(sorted(map(int, face)))
            counts[key] += 1
            opposite[key] = int(other)
    if any(n not in (1, 2) for n in counts.values()) or set(tags) != {'start', 'end', 'interface'}:
        raise ValueError('invalid mesh boundary or tags')
    boundary = {face for face, n in counts.items() if n == 1}
    if backflow_faces is not None:
        start = {tuple(sorted(face)) for face in tags['start']}
        expected = [index for index, face in enumerate(sorted(boundary)) if face in start]
        if backflow_faces != expected:
            raise ValueError('backflow faces do not match start boundary')
        if velocity is None or mesh_velocity is None:
            raise ValueError('missing backflow velocity fields')
        shape, weights = face_rule(order)
    seen, fixed = set(), set()
    for name, faces in tags.items():
        for face in faces:
            if len(face) != 3 or any(type(v) is not int for v in face):
                raise ValueError('invalid boundary face')
            a, b, c = face
            key = tuple(sorted(face))
            if key not in boundary or key in seen:
                raise ValueError('missing or duplicate boundary face')
            seen.add(key)
            area_normal = np.cross(points[b]-points[a], points[c]-points[a])/2
            if np.dot(area_normal, points[opposite[key]]-points[a]) >= 0:
                raise ValueError('invalid boundary orientation')
            edge_nodes = [edges[tuple(sorted(pair))] for pair in ((a, b), (a, c), (b, c))]
            if name == 'interface':
                fixed.update((a, b, c, *edge_nodes))
            else:
                # The integral of a quadratic triangle vertex basis is zero;
                # each edge basis integrates to one third of the area.
                load = (50_000. if name == 'start' else 0.)*area_normal/3
                for node in edge_nodes:
                    residual[node] += load
                    scale[node] += np.abs(load)
                if name == 'start' and backflow_faces is not None:
                    area = np.linalg.norm(area_normal)
                    normal = area_normal / area
                    indices = [a, b, c, *edge_nodes]
                    relative = shape @ (velocity[indices] - mesh_velocity[indices])
                    gamma = 0.2 * np.maximum(-(relative @ normal), 0.)
                    contribution = area * (shape.T @ (weights[:, None] * gamma[:, None] * relative))
                    residual[indices] += contribution
                    scale[indices] += np.abs(contribution)
    if seen != boundary or not fixed:
        raise ValueError('boundary tags do not cover the mesh')
    return fixed


def field(value, shape):
    result = np.asarray(value, dtype=float)
    if result.shape != shape or not np.isfinite(result).all():
        raise ValueError('malformed or nonfinite field')
    return result


def endpoint_mesh_velocity(reference, points, old_points, dt, data, old_velocity, fixed_wall):
    n = len(reference)
    if fixed_wall:
        return np.zeros((n, 3))
    if 'initial_mesh_velocity' in data or 'endpoint_mesh_velocity' in data:
        if 'initial_mesh_velocity' not in data or 'endpoint_mesh_velocity' not in data:
            raise ValueError('both quadratic mesh velocities are required')
        initial = field(data['initial_mesh_velocity'], (n, 3))
        endpoint = field(data['endpoint_mesh_velocity'], (n, 3))
        error = np.max(np.abs(initial + endpoint - 2*(points-old_points)/dt))
        scale = max(1., float(np.max(np.abs(initial))), float(np.max(np.abs(endpoint))))
        if error > 1e-8*scale:
            raise ValueError('quadratic mesh velocity mismatch')
        return endpoint
    if data['step_index'] == 1:
        old_solid_velocity = field(data['old_solid_velocity'], (data['solid_vertices'], 3))
        if (np.any(old_solid_velocity != 0)
                or np.any(old_velocity != 0) or not np.array_equal(old_points, reference)):
            raise ValueError('first-step rest state required to infer mesh velocity')
        # The quadratic trajectory starts at rest, so its endpoint derivative
        # is twice its secant velocity.
        return 2*(points-old_points)/dt
    raise ValueError('later coupled steps require recorded mesh velocities')


def audit(reference, cells, tags, data):
    nodes, edges = velocity_nodes(cells, len(reference))
    n, nv = len(reference), len(reference)+len(edges)
    fixed_wall = data.get('schema') == 'heart-svmultiphysics-pipe-fluid-probe-v1'
    if fixed_wall:
        fixed_mode = data.get('mode')
        if (fixed_mode not in ('step', 'step_tight', 'step_continuity') or data.get('coupled_fsi') is not False
                or data.get('fluid_vertices') != n or data.get('fluid_tetrahedra') != len(cells)
                or data.get('velocity_nodes') != nv or data.get('port_start_pressure') != 50_000.
                or data.get('port_end_pressure') != 0. or data.get('source_coordinate_scale_for_probe') != 1.):
            raise ValueError('unexpected fixed-wall configuration')
        if fixed_mode != 'step' and (data.get('fluid_sparse_relative_tolerance') != 1e-11
                or data.get('weak_continuity_enabled') is not (fixed_mode == 'step_continuity')
                or data.get('weak_continuity_absolute') != 1e-10
                or data.get('weak_continuity_relative') != 1e-7):
            raise ValueError('unexpected fixed-wall continuity configuration')
        step = data['step']
        points, old_points = reference, reference
        velocity = field(step['velocity'], (nv, 3))
        old_velocity = np.zeros((nv, 3))
        pressure = field(step['pressure'], (n,))
        dt, mode, recorded = step['dt'], 'stokes', None
        backflow_faces = None
    else:
        if (data.get('schema') != 'heart-svmultiphysics-pipe-fsi-probe-v1'
                or data.get('completed') is not True or type(data.get('step_index')) is not int
                or data.get('fluid_vertices') != n or data.get('fluid_cells') != len(cells)
                or data.get('fluid_nodes') != nv or data.get('density') != 1. or data.get('source_scale') != 1.
                or not np.array_equal(field(data['fluid_reference_points'], (n, 3)), reference)):
            raise ValueError('unexpected coupled trace configuration')
        points = field(data['endpoint_fluid_points'], (n, 3))
        old_points = field(data['old_fluid_points'], (n, 3))
        velocity = field(data['fluid_velocity'], (nv, 3))
        old_velocity = field(data['old_fluid_velocity'], (nv, 3))
        pressure = field(data['fluid_pressure'], (n,))
        recorded = field(data['stage_reaction'], (nv, 3))
        dt, mode = data['dt'], data.get('fluid_mode', 'stokes')
        if data.get('coupling_method') == 'multisecant_backflow_80':
            if (mode != 'nonlinear' or data.get('backflow_coefficient') != 0.2
                    or data.get('backflow_boundary_tag') != 'start'
                    or data.get('backflow_face_count') != len(tags['start'])
                    or not isinstance(data.get('backflow_faces'), list)):
                raise ValueError('unexpected backflow configuration')
            backflow_faces = data['backflow_faces']
        elif any(key in data for key in ('backflow_coefficient','backflow_boundary_tag','backflow_face_count','backflow_faces')):
            raise ValueError('unexpected backflow metadata')
        else:
            backflow_faces = None
    if (data.get('physical_units_verified') is not False or data.get('external_solver_comparison') is not False
            or dt != 1e-4 or mode not in ('stokes', 'nonlinear')):
        raise ValueError('unexpected scope, timestep or fluid mode')
    vertex_mesh_velocity = endpoint_mesh_velocity(reference, points, old_points, dt, data, old_velocity, fixed_wall)
    mesh_velocity = np.zeros((nv, 3))
    mesh_velocity[:n] = vertex_mesh_velocity
    for (a, b), index in edges.items():
        mesh_velocity[index] = (vertex_mesh_velocity[a]+vertex_mesh_velocity[b])/2
    results = []
    for order in (4, 5):
        momentum, scale, weak = assemble_volume(points, cells, nodes, velocity, old_velocity,
                                                mesh_velocity, pressure, 1., 0.04, dt, mode, order)
        fixed = boundaries(points, cells, edges, tags, momentum, scale, backflow_faces=backflow_faces,
                           velocity=velocity, mesh_velocity=mesh_velocity, order=order)
        results.append((momentum, scale, weak, fixed))
    low, high = results
    if low[3] != high[3]:
        raise ValueError('boundary nodes changed')
    free = np.ones(nv, dtype=bool)
    free[list(high[3])] = False
    boundary_error = float(np.max(np.abs(velocity[~free]-mesh_velocity[~free])))
    denominator = max(float(np.max(high[1][free])), 1e-300)
    relative_free = float(np.max(np.abs(high[0][free]))/denominator)
    quadrature_error = float(np.max(np.abs(high[0]-low[0]))/denominator)
    continuity = float(np.max(np.abs(high[2])))
    weak_quadrature_error = float(np.max(np.abs(high[2]-low[2])))
    reaction_error = None if recorded is None else float(np.max(np.abs(high[0]-recorded))/denominator)
    if (not np.isfinite([relative_free, quadrature_error, continuity, weak_quadrature_error, boundary_error]).all()
            or boundary_error > (1e-10 if fixed_wall else 1e-7)
            or relative_free > 1e-7 or quadrature_error > 1e-10
            or (reaction_error is not None and (not np.isfinite(reaction_error) or reaction_error > 1e-7))):
        raise ValueError('independent momentum or quadrature gate failed')
    if fixed_wall and abs(continuity-step['maximum_weak_divergence']) > 1e-12:
        raise ValueError('reported continuity diagnostic mismatch')
    result = {'checks_passed':True, 'mode':mode, 'coupled_fsi':not fixed_wall,
            'relative_free_momentum_residual':relative_free, 'relative_quadrature_difference':quadrature_error,
            'maximum_weak_divergence':continuity, 'weak_quadrature_difference':weak_quadrature_error,
            'maximum_boundary_velocity_error':boundary_error,
            'relative_recorded_reaction_difference':reaction_error,
            'scope':'Independent P2 momentum and P1 continuity integration with fixed numerical pipe parameters; not cross-solver or clinical validation.'}
    if backflow_faces is not None:
        result['backflow_coefficient'] = 0.2
        result['backflow_boundary_tag'] = 'start'
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fluid', type=Path)
    parser.add_argument('tags', type=Path)
    parser.add_argument('trace', type=Path)
    parser.add_argument('new_report', type=Path)
    args = parser.parse_args()
    reference, cells = read_output(args.fluid)
    report = audit(reference, cells, json.loads(args.tags.read_bytes()), json.loads(args.trace.read_bytes()))
    report['schema'] = 'heart-svmultiphysics-pipe-momentum-audit-v1'
    for key, path in (('fluid_sha256', args.fluid), ('tags_sha256', args.tags), ('trace_sha256', args.trace)):
        report[key] = hashlib.sha256(path.read_bytes()).hexdigest()
    with args.new_report.open('x') as out:
        json.dump(report, out, sort_keys=True, indent=2, allow_nan=False)
        out.write('\n')


if __name__ == '__main__':
    main()
