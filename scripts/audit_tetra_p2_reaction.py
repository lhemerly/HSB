#!/usr/bin/env python3
"""Independently integrate P2 ALE momentum reactions for a mixed-boundary case."""
import json
import sys
from pathlib import Path

import numpy as np
from audit_tetra_oseen_volume import quadrature
from audit_tetra_p2 import basis
from audit_tetra_p2_duct import edge_map, face_rule


def kinetic_traction(d, stage_velocity, order):
    """Integrate the declared kinetic-corrected traction on selected faces."""
    faces = d.get('kinetic_pressure_faces', [])
    selected = d['traction_faces']
    if len(set(faces)) != len(faces) or not set(faces).issubset(selected):
        raise ValueError('invalid kinetic pressure faces')
    load = np.zeros_like(stage_velocity, dtype=float)
    if not faces:
        return load, 0.
    edges = edge_map(np.asarray(d['cells']), np.asarray(d['cell_nodes']))
    shape, weights = face_rule(order)
    for index in faces:
        face = d['boundary_faces'][index]
        vertices = face['vertices']
        nodes = [*vertices, *[edges[tuple(sorted((vertices[a], vertices[b])))]
                              for a, b in ((0, 1), (0, 2), (1, 2))]]
        u = shape @ stage_velocity[nodes]
        traction = 0.5 * d['rho'] * np.sum(u*u, axis=1)[:, None] * np.asarray(face['normal'])
        load[nodes] += face['area'] * (shape.T @ (weights[:, None] * traction))
    return load, float(np.sum(load * stage_velocity))


def integrate(d, order, mode='nonlinear', theta=1.):
    xyz = np.asarray(d['vertices'])
    cells = np.asarray(d['cells'])
    nodes = np.asarray(d['cell_nodes'])
    velocity = np.asarray(d['velocity'])
    previous = np.asarray(d['initial_velocity'])
    mesh_velocity = np.asarray(d['mesh_velocity'])
    force = np.asarray(d['body_force'])
    pressure = np.asarray(d['pressure'])
    lam, weights = quadrature(order)
    residual = np.zeros_like(velocity)
    total_volume_term = np.zeros(3)
    for vertices, local in zip(cells, nodes):
        matrix = np.column_stack((np.ones(4), xyz[vertices]))
        volume = abs(np.linalg.det(matrix)) / 6
        gradients = np.linalg.inv(matrix)[1:, :].T
        shape, grad = basis(lam, gradients)
        w = weights * volume
        endpoint = shape @ velocity[local]
        before = shape @ previous[local]
        current = theta*endpoint+(1.-theta)*before
        mesh = shape @ mesh_velocity[local]
        body = shape @ force[local]
        stage_nodes = theta*velocity[local]+(1.-theta)*previous[local]
        grad_u = np.einsum('ik,qij->qkj', stage_nodes, grad)
        if mode not in ('nonlinear', 'stokes'):
            raise ValueError('unsupported momentum audit mode')
        advector = current - mesh if mode == 'nonlinear' else -mesh
        convection = np.einsum('qkj,qj->qk', grad_u, advector)
        momentum = d['rho'] * ((endpoint - before) / d['dt'] + convection) - body
        total_volume_term += w @ momentum
        transient = shape.T @ (w[:, None] * momentum)
        viscous = d['mu'] * np.einsum('q,qij,qkj->ik', w, grad, grad_u)
        form = d.get('viscous_form', 'vector_laplacian')
        if form == 'symmetric_gradient':
            viscous += d['mu'] * np.einsum('q,qia,qak->ik', w, grad, grad_u)
        elif form != 'vector_laplacian':
            raise ValueError('unsupported viscous form')
        press = -np.einsum('q,q,qij->ij', w, lam @ pressure[vertices], grad)
        residual[local] += transient + viscous + press
    edges = edge_map(cells, nodes)
    face_shape, face_weights = face_rule(order)
    total_traction = np.zeros(3)
    for face_index, traction in zip(d['traction_faces'], d['traction']):
        face = d['boundary_faces'][face_index]
        v = face['vertices']
        indices = [*v, edges[tuple(sorted((v[0], v[1])))],
                   edges[tuple(sorted((v[0], v[2])))], edges[tuple(sorted((v[1], v[2])))]]
        traction = np.asarray(traction)
        traction = np.asarray(traction)
        if traction.shape == (3,):
            residual[indices] -= face['area'] * (face_shape.T @ face_weights)[:, None] * traction
            total_traction += face['area'] * traction
        elif traction.shape == (6, 3):
            values = face_shape @ traction
            residual[indices] -= face['area'] * (face_shape.T @ (face_weights[:, None] * values))
            total_traction += face['area'] * (face_weights @ values)
        else:
            raise ValueError('traction shape')
    if d.get('kinetic_pressure_faces'):
        if mode != 'nonlinear':
            raise ValueError('kinetic pressure requires nonlinear mode')
        stage = theta * velocity + (1. - theta) * previous
        extra, _ = kinetic_traction(d, stage, order)
        residual -= extra
        total_traction += np.sum(extra, axis=0)
    return residual, total_volume_term - total_traction


def integrate_energy(d, order, mode='nonlinear'):
    xyz = np.asarray(d['vertices'])
    old_xyz = np.asarray(d['old_vertices'])
    cells = np.asarray(d['cells'])
    nodes = np.asarray(d['cell_nodes'])
    velocity = np.asarray(d['velocity'])
    old = np.asarray(d['initial_velocity'])
    mesh = np.asarray(d['mesh_velocity'])
    force = np.asarray(d['body_force'])
    pressure = np.asarray(d['pressure'])
    lam, weights = quadrature(order)
    result = dict(old_fluid_kinetic=0.,old_fluid_kinetic_mapped=0.,new_fluid_kinetic=0.,
                  backward_euler_dissipation=0.,viscous_power=0.,convection_power=0.,
                  pressure_power=0.,body_force_power=0.,traction_power=0.)
    if mode not in ('nonlinear','stokes'):
        raise ValueError('unsupported energy audit mode')
    for vertices, local in zip(cells,nodes):
        matrix = np.column_stack((np.ones(4),xyz[vertices]))
        old_matrix = np.column_stack((np.ones(4),old_xyz[vertices]))
        vol = abs(np.linalg.det(matrix))/6
        old_vol = abs(np.linalg.det(old_matrix))/6
        gradients = np.linalg.inv(matrix)[1:,:].T
        shape,grad = basis(lam,gradients)
        before = shape@old[local]
        current = shape@velocity[local]
        w = shape@mesh[local]
        body = shape@force[local]
        grad_u = np.einsum('ik,qij->qkj',velocity[local],grad)
        advection = np.einsum('qkj,qj->qk',grad_u,current-w if mode=='nonlinear' else -w)
        result['old_fluid_kinetic'] += .5*d['rho']*old_vol*np.dot(weights,np.sum(before**2,axis=1))
        result['old_fluid_kinetic_mapped'] += .5*d['rho']*vol*np.dot(weights,np.sum(before**2,axis=1))
        result['new_fluid_kinetic'] += .5*d['rho']*vol*np.dot(weights,np.sum(current**2,axis=1))
        result['backward_euler_dissipation'] += .5*d['rho']*vol*np.dot(weights,np.sum((current-before)**2,axis=1))
        result['viscous_power'] += d['mu']*vol*np.dot(weights,np.sum(grad_u**2,axis=(1,2)))
        if d.get('viscous_form', 'vector_laplacian') == 'symmetric_gradient':
            result['viscous_power'] += d['mu']*vol*np.dot(weights,np.einsum('qij,qji->q',grad_u,grad_u))
        result['convection_power'] += d['rho']*vol*np.dot(weights,np.sum(current*advection,axis=1))
        result['pressure_power'] -= vol*np.dot(weights,(lam@pressure[vertices])*np.trace(grad_u,axis1=1,axis2=2))
        result['body_force_power'] += vol*np.dot(weights,np.sum(current*body,axis=1))
    edges = edge_map(cells,nodes)
    face_shape,face_weights = face_rule(order)
    for face_index,traction in zip(d['traction_faces'],d['traction']):
        face = d['boundary_faces'][face_index]
        v = face['vertices']
        indices = [*v,edges[tuple(sorted((v[0],v[1])))],edges[tuple(sorted((v[0],v[2])))],
                   edges[tuple(sorted((v[1],v[2])))]]
        traction = np.asarray(traction)
        if traction.shape == (3,):
            values = np.broadcast_to(traction, (len(face_weights), 3))
        elif traction.shape == (6, 3):
            values = face_shape @ traction
        else:
            raise ValueError('traction shape')
        result['traction_power'] += face['area'] * np.dot(
            face_weights, np.sum((face_shape @ velocity[indices]) * values, axis=1)
        )
    if d.get('kinetic_pressure_faces'):
        if mode != 'nonlinear':
            raise ValueError('kinetic pressure requires nonlinear mode')
        _, power = kinetic_traction(d, velocity, order)
        result['traction_power'] += power
    result['momentum_residual_power'] = float(np.sum(np.asarray(d['momentum_residual_n'])*velocity))
    result['fluid_balance_residual'] = (result['new_fluid_kinetic']-result['old_fluid_kinetic_mapped']
        +result['backward_euler_dissipation']+d['dt']*(result['viscous_power']+result['convection_power']
        +result['pressure_power']-result['body_force_power']-result['traction_power']-result['momentum_residual_power']))
    return {k:float(v) for k,v in result.items()}


def main():
    d = json.loads(Path(sys.argv[1]).read_text())
    assert d['schema'] == 'tetra-p2-reaction-fixture-v1'
    assert d['rho'] == 2. and d['mu'] == 0.3 and d['dt'] == 0.1 and d['rate'] == 0.2
    out = Path(sys.argv[2])
    low, _ = integrate(d, 6)
    actual, global_balance = integrate(d, 8)
    reported = np.asarray(d['momentum_residual_n'])
    fixed = np.zeros(len(reported), dtype=bool)
    fixed[np.asarray(d['boundary_nodes'], dtype=int)] = True
    alpha = d['rate'] / (1. + d['rate'] * d['dt'])
    xyz = np.asarray(d['nodes'])
    exact = np.column_stack((alpha * xyz[:, 0], -alpha * xyz[:, 1], np.zeros(len(xyz))))
    metrics = {
        'maximum_reaction_error_n': float(np.max(np.abs(actual - reported))),
        'maximum_constrained_reaction_n': float(np.max(np.abs(actual[fixed]))),
        'maximum_free_residual_n': float(np.max(np.abs(actual[~fixed]))),
        'quadrature_difference_n': float(np.max(np.abs(actual - low))),
        'global_balance_error_n': float(np.max(np.abs(np.sum(actual, axis=0) - global_balance))),
        'velocity_error_m_s': float(np.max(np.abs(np.asarray(d['velocity']) - exact))),
        'pressure_error_pa': float(np.max(np.abs(np.asarray(d['pressure'])))),
    }
    checks = {
        'nonzero_constraint_reactions': metrics['maximum_constrained_reaction_n'] > 1e-4,
        'node_reactions_match_independent_integration': metrics['maximum_reaction_error_n'] < 1e-10,
        'free_momentum_equations': metrics['maximum_free_residual_n'] < 1e-10,
        'quadrature_agreement': metrics['quadrature_difference_n'] < 1e-10,
        'global_momentum_balance': metrics['global_balance_error_n'] < 1e-10,
        'manufactured_velocity': metrics['velocity_error_m_s'] < 1e-8,
        'manufactured_pressure': metrics['pressure_error_pa'] < 1e-8,
    }
    checks = {k: bool(v) for k, v in checks.items()}
    result = {'schema': 'tetra-p2-reaction-audit-v1',
              'status': 'passed' if all(checks.values()) else 'failed',
              'checks': checks, 'metrics': metrics,
              'limitations': 'One synthetic mixed-boundary nonlinear ALE step; no general FSI, convergence, or clinical validation.'}
    with out.open('x') as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write('\n')
    print(json.dumps(result))
    return 0 if all(checks.values()) else 1


if __name__ == '__main__':
    raise SystemExit(main())
