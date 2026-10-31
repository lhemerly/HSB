#!/usr/bin/env python3
"""Independently reconstruct the pressure-driven P2 backflow fixture."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_tetra_p2_duct import edge_map, face_rule
from audit_tetra_p2_reaction import integrate, integrate_energy
from audit_tetra_oseen_volume import quadrature
from audit_tetra_p2 import basis


def backflow_load(data, velocity, order):
    edges = edge_map(np.asarray(data['cells']), np.asarray(data['cell_nodes']))
    shape, weight = face_rule(order)
    mesh = np.asarray(data['mesh_velocity'])
    residual = np.zeros_like(velocity)
    for face_index in data['backflow_faces']:
        face = data['boundary_faces'][face_index]
        a, b, c = face['vertices']
        nodes = [a, b, c, edges[tuple(sorted((a,b)))], edges[tuple(sorted((a,c)))], edges[tuple(sorted((b,c)))]]
        relative = shape @ (velocity[nodes]-mesh[nodes])
        normal_speed = relative @ np.asarray(face['normal'])
        gamma = data['backflow_coefficient'] * data['rho'] * np.maximum(-normal_speed, 0.)
        residual[nodes] += face['area'] * shape.T @ (weight[:, None] * gamma[:, None] * relative)
    return residual


def midpoint_energy(data, velocity, pressure, reaction, theta, backflow, order):
    lam, weights = quadrature(order)
    points, cells, nodes = (np.asarray(data[key]) for key in ('vertices', 'cells', 'cell_nodes'))
    old, mesh, body = (np.asarray(data[key]) for key in ('initial_velocity', 'mesh_velocity', 'body_force'))
    old_kinetic = new_kinetic = viscous = convection = pressure_power = body_power = 0.
    for cell, local in zip(cells, nodes):
        matrix = np.column_stack((np.ones(4), points[cell]))
        volume = abs(np.linalg.det(matrix))/6
        gradients = np.linalg.inv(matrix)[1:, :].T
        shape, grad = basis(lam, gradients)
        before, after = shape @ old[local], shape @ velocity[local]
        stage = theta*after + (1-theta)*before
        stage_nodes = theta*velocity[local] + (1-theta)*old[local]
        gradient_u = np.einsum('ik,qij->qkj', stage_nodes, grad)
        advection = np.einsum('qkj,qj->qk', gradient_u, stage-shape@mesh[local])
        factor = volume*weights
        old_kinetic += 0.5*data['rho']*np.dot(factor, np.sum(before*before, axis=1))
        new_kinetic += 0.5*data['rho']*np.dot(factor, np.sum(after*after, axis=1))
        viscous += data['mu']*np.dot(factor, np.sum(gradient_u*gradient_u, axis=(1,2))
                                    + np.einsum('qij,qji->q', gradient_u, gradient_u))
        convection += data['rho']*np.dot(factor, np.sum(stage*advection, axis=1))
        pressure_power -= np.dot(factor, (lam@pressure[cell])*np.trace(gradient_u, axis1=1, axis2=2))
        body_power += np.dot(factor, np.sum(stage*(shape@body[local]), axis=1))
    edges = edge_map(cells, nodes)
    shape, weights = face_rule(order)
    stage_nodes = theta*velocity+(1-theta)*old
    traction_power = -float(np.sum(backflow*stage_nodes))
    for index, traction in zip(data['traction_faces'], data['traction']):
        face = data['boundary_faces'][index]
        a,b,c = face['vertices']
        local = [a,b,c,edges[tuple(sorted((a,b)))],edges[tuple(sorted((a,c)))],edges[tuple(sorted((b,c)))]]
        traction_power += face['area']*float(np.dot(weights, (shape@stage_nodes[local])@np.asarray(traction)))
    residual_power = float(np.sum(reaction*stage_nodes))
    balance = new_kinetic-old_kinetic+data['dt']*(viscous+convection+pressure_power-body_power-traction_power-residual_power)
    return float(balance), traction_power


def audit(data):
    if (data.get('schema') != 'heart-p2-backflow-fixture-v1' or data.get('backflow_coefficient') != 0.2
            or data.get('rho') != 1. or data.get('mu') != 0.1 or data.get('dt') != 0.05
            or data.get('viscous_form') != 'symmetric_gradient'
            or [run['mode'] for run in data['runs']] != ['picard', 'newton', 'newton_line_search']
            or not data['backflow_faces'] or len(set(data['backflow_faces'])) != len(data['backflow_faces'])
            or not set(data['backflow_faces']).issubset(data['traction_faces'])):
        raise ValueError('unexpected fixture configuration')
    rows, velocities = [], []
    theta = data.get('theta', 1.)
    if theta not in (0.5, 1.):
        raise ValueError('unsupported time scheme')
    for run in data['runs']:
        case = dict(data)
        case.update(velocity=run['velocity'], pressure=run['pressure'],
                    momentum_residual_n=run['momentum_residual_n'], old_vertices=data.get('old_vertices', data['vertices']))
        velocity = np.asarray(run['velocity'], dtype=float)
        recorded = np.asarray(run['momentum_residual_n'], dtype=float)
        pressure = np.asarray(run['pressure'], dtype=float)
        if (velocity.shape != recorded.shape or pressure.shape != (len(data['vertices']),)
                or not np.isfinite(velocity).all() or not np.isfinite(recorded).all()
                or not np.isfinite(pressure).all()
                or any(not np.isfinite(np.asarray(data[key], dtype=float)).all()
                       for key in ('initial_velocity','mesh_velocity','body_force'))):
            raise ValueError('invalid velocity or momentum')
        stage_velocity = theta*velocity+(1-theta)*np.asarray(data['initial_velocity'])
        low, _ = integrate(case, 6, mode='nonlinear', theta=theta)
        high, _ = integrate(case, 8, mode='nonlinear', theta=theta)
        low += backflow_load(case, stage_velocity, 6)
        backflow = backflow_load(case, stage_velocity, 8)
        high += backflow
        free = np.ones(len(velocity), dtype=bool)
        free[np.asarray(data['boundary_nodes'], dtype=int)] = False
        difference = float(np.max(np.abs(high-recorded)))
        free_residual = float(np.max(np.abs(high[free])))
        quadrature_error = float(np.max(np.abs(high-low)))
        stabilization_power = float(np.sum(backflow*stage_velocity))
        if theta == 1.:
            energy = integrate_energy(case, 8, mode='nonlinear')
            traction_power = energy['traction_power'] - stabilization_power
            balance = (energy['new_fluid_kinetic']-energy['old_fluid_kinetic_mapped']
                       +energy['backward_euler_dissipation']+data['dt']*(energy['viscous_power']
                       +energy['convection_power']+energy['pressure_power']-energy['body_force_power']
                       -traction_power-energy['momentum_residual_power']))
        else:
            balance, traction_power = midpoint_energy(case, velocity, np.asarray(run['pressure']), recorded, theta, backflow, 8)
        traction_error = abs(traction_power-run['traction_power_w'])
        if (not np.isfinite([difference, free_residual, quadrature_error, stabilization_power, balance,
                             traction_error, run['energy_residual_j']]).all()
                or difference > 1e-10 or free_residual > 1e-10 or quadrature_error > 1e-10
                or stabilization_power <= 0. or abs(balance) > 1e-10 or traction_error > 1e-10
                or abs(run['energy_residual_j']) > 1e-10 or run['solves'] <= 1):
            raise ValueError('independent backflow momentum or energy gate failed')
        rows.append({'mode':run['mode'],'momentum_reconstruction_error':difference,
                     'maximum_free_residual':free_residual,'quadrature_difference':quadrature_error,
                     'backflow_power':stabilization_power,'traction_power_error':traction_error,
                     'independent_energy_residual':float(balance)})
        velocities.append(velocity)
    mode_difference = max(float(np.max(np.abs(velocities[0]-v))) for v in velocities[1:])
    baseline = np.asarray(data['baseline_velocity'], dtype=float)
    if baseline.shape != velocities[0].shape or not np.isfinite(baseline).all():
        raise ValueError('invalid baseline velocity')
    baseline_difference = float(np.max(np.abs(velocities[0]-baseline)))
    if mode_difference > 1e-9 or baseline_difference <= 1e-12:
        raise ValueError('nonlinear modes disagree')
    result = {'schema':'heart-p2-backflow-audit-v1','checks_passed':True,'runs':rows,
            'maximum_mode_velocity_difference':mode_difference, 'maximum_baseline_velocity_difference':baseline_difference,
            'scope':'Synthetic pressure-driven P2 test; no pipe, upstream or clinical validation.'}
    if 'moving' in data:
        result['moving'] = audit(data['moving'])
    if 'midpoint' in data:
        result['midpoint'] = audit(data['midpoint'])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('trace', type=Path)
    parser.add_argument('new_report', type=Path)
    args = parser.parse_args()
    raw = args.trace.read_bytes()
    result = audit(json.loads(raw))
    result['trace_sha256'] = hashlib.sha256(raw).hexdigest()
    with args.new_report.open('x') as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')


if __name__ == '__main__':
    main()
