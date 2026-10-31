#!/usr/bin/env python3
"""Independently audit an accelerated, mixed-boundary nonlinear ALE case."""
import json
import itertools
import sys
from pathlib import Path

import numpy as np
from audit_tetra_p2_reaction import integrate, integrate_energy


def general_geometry(d):
    geometry = d['geometry_case']
    old = np.asarray(d['old_vertices'])
    end = np.asarray(geometry['vertices'])
    delta = np.asarray(geometry['displacement'])
    initial = np.asarray(geometry['initial_velocity'])
    first = d['dt']*initial
    second = delta-first
    expected_end_velocity = (2*delta/d['dt'])-initial
    old_volume = 0.
    end_volume = 0.
    minimum = float('inf')
    high_order = 0.
    for ids in d['cells']:
        ids = np.asarray(ids)
        old_volume += abs(np.linalg.det(np.column_stack((np.ones(4),old[ids]))))/6
        end_volume += abs(np.linalg.det(np.column_stack((np.ones(4),end[ids]))))/6
        coefficients = np.stack([old[ids[1:]]-old[ids[0]],
                                 first[ids[1:]]-first[ids[0]],
                                 second[ids[1:]]-second[ids[0]]],axis=2)
        poly = np.zeros(7)
        for perm in itertools.permutations(range(3)):
            inversions = sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
            term = np.array([1.])
            for row, column in enumerate(perm):
                term = np.polynomial.polynomial.polymul(term, coefficients[row,column])
            poly[:len(term)] += (-1 if inversions%2 else 1)*term
        poly /= poly[0]
        roots = np.polynomial.polynomial.polyroots(np.polynomial.polynomial.polyder(poly))
        times = [0.,1.] + [float(r.real) for r in roots if abs(r.imag)<1e-9 and 0.<r.real<1.]
        minimum = min(minimum,*(float(np.polynomial.polynomial.polyval(t,poly)) for t in times))
        high_order = max(high_order,float(np.max(abs(poly[3:]))))
    x, weights = np.polynomial.legendre.leggauss(8)
    x, weights = (x+1)/2, weights/2
    swept = 0.
    for face in d['boundary_faces']:
        v = face['vertices']
        for t,w in zip(x,weights):
            p = old[v]+t*first[v]+t*t*second[v]
            derivative = first[v]+2*t*second[v]
            swept += w*np.dot(np.mean(derivative,axis=0),np.cross(p[1]-p[0],p[2]-p[0])/2)
    return {
        'nonaffine_jacobian_exact_minimum':minimum,
        'nonaffine_jacobian_lower_bound':float(geometry['minimum_jacobian_ratio']),
        'nonaffine_high_order_coefficient':high_order,
        'nonaffine_swept_error_m3':float(abs(swept-(end_volume-old_volume))),
        'nonaffine_reported_swept_error_m3':float(abs(swept-geometry['swept_volume'])),
        'nonaffine_endpoint_velocity_error_m_s':float(np.max(abs(expected_end_velocity-np.asarray(geometry['endpoint_velocity'])))),
        'nonaffine_endpoint_position_error_m':float(np.max(abs(old+delta-end))),
    }


def main():
    d = json.loads(Path(sys.argv[1]).read_text())
    assert d['schema'] == 'tetra-ale-quadratic-fixture-v1'
    assert d['rho'] == 2. and d['mu'] == 0.3 and d['dt'] == 0.1
    assert d['rate'] == 0.2 and d['acceleration'] == 0.5
    old = np.asarray(d['old_vertices'])
    end = np.asarray(d['vertices'])
    delta = np.asarray(d['displacement'])
    initial_v = np.asarray(d['initial_mesh_vertex_velocity'])
    nodes = np.asarray(d['nodes'])
    dt, rate, acceleration = d['dt'], d['rate'], d['acceleration']
    stretch = 1. + rate*dt + 0.5*acceleration*dt*dt
    alpha = (rate + acceleration*dt) / stretch
    expected_delta = np.column_stack(((stretch-1.)*old[:,0], np.zeros((len(old),2))))
    expected_initial = np.column_stack((rate*old[:,0], np.zeros((len(old),2))))
    expected_mesh_v = np.column_stack((alpha*nodes[:,0], np.zeros((len(nodes),2))))
    expected_u = np.column_stack((alpha*nodes[:,0], -alpha*nodes[:,1], np.zeros(len(nodes))))
    expected_body = np.column_stack((2*acceleration*nodes[:,0]/stretch,
        2*((rate-alpha)*nodes[:,1]/dt+alpha*alpha*nodes[:,1]), np.zeros(len(nodes))))
    old_volume = 0.
    end_volume = 0.
    for ids in d['cells']:
        old_volume += abs(np.linalg.det(np.column_stack((np.ones(4),old[ids]))))/6
        end_volume += abs(np.linalg.det(np.column_stack((np.ones(4),end[ids]))))/6
    points, weights = np.polynomial.legendre.leggauss(8)
    points, weights = (points+1.)/2., weights/2.
    swept = 0.
    first = dt*initial_v
    second = delta-first
    for face in d['boundary_faces']:
        v = face['vertices']
        for t, w in zip(points, weights):
            position = old[v]+t*first[v]+t*t*second[v]
            velocity_in_fraction = first[v]+2*t*second[v]
            area_vector = np.cross(position[1]-position[0],position[2]-position[0])/2.
            swept += w*np.dot(np.mean(velocity_in_fraction,axis=0), area_vector)
    reaction, global_balance = integrate(d, 8)
    energy = integrate_energy(d, 8)
    energy_errors = {k: abs(v-d['energy'][k]) for k,v in energy.items()}
    energy_keys = {'old_fluid_kinetic','old_fluid_kinetic_mapped','new_fluid_kinetic',
                   'backward_euler_dissipation','fluid_balance_residual'}
    fixed = np.zeros(len(nodes),dtype=bool)
    fixed[np.asarray(d['boundary_nodes'],dtype=int)] = True
    lower = float(d['minimum_jacobian_ratio'])
    reported = np.asarray(d['momentum_residual_n'])
    metrics = {
        'displacement_error_m': float(np.max(abs(delta-expected_delta))),
        'initial_mesh_velocity_error_m_s': float(np.max(abs(initial_v-expected_initial))),
        'endpoint_mesh_velocity_error_m_s': float(np.max(abs(np.asarray(d['mesh_velocity'])-expected_mesh_v))),
        'velocity_error_m_s': float(np.max(abs(np.asarray(d['velocity'])-expected_u))),
        'pressure_error_pa': float(np.max(abs(np.asarray(d['pressure'])))),
        'body_force_error': float(np.max(abs(np.asarray(d['body_force'])-expected_body))),
        'independent_swept_volume_error_m3': float(abs(swept-(end_volume-old_volume))),
        'reported_swept_volume_error_m3': float(abs(swept-d['swept_volume'])),
        'reaction_error_n': float(np.max(abs(reaction-reported))),
        'free_momentum_error_n': float(np.max(abs(reaction[~fixed]))),
        'global_momentum_error_n': float(np.max(abs(np.sum(reaction,axis=0)-global_balance))),
        'maximum_energy_term_difference_j':float(max(v for k,v in energy_errors.items() if k in energy_keys)),
        'maximum_power_term_difference_w':float(max(v for k,v in energy_errors.items() if k not in energy_keys)),
        'fluid_discrete_energy_balance_j':energy['fluid_balance_residual'],
        'body_force_power_w':energy['body_force_power'],
        'traction_power_w':energy['traction_power'],
        'nonlinear_convection_power_w':energy['convection_power'],
        'jacobian_lower_bound': lower,
        'analytic_minimum_jacobian_ratio': 1.,
        'endpoint_vs_secant_mesh_velocity_m_s': float(abs((rate+acceleration*dt)-(stretch-1.)/dt)),
    }
    metrics.update(general_geometry(d))
    checks = {
        'prescribed_path': metrics['displacement_error_m']<1e-13 and metrics['initial_mesh_velocity_error_m_s']<1e-13,
        'endpoint_velocity': metrics['endpoint_mesh_velocity_error_m_s']<1e-12,
        'endpoint_differs_from_secant': metrics['endpoint_vs_secant_mesh_velocity_m_s']>0.01,
        'manufactured_velocity': metrics['velocity_error_m_s']<1e-8,
        'manufactured_pressure': metrics['pressure_error_pa']<1e-8,
        'manufactured_forcing': metrics['body_force_error']<1e-12,
        'swept_volume': metrics['independent_swept_volume_error_m3']<1e-12 and metrics['reported_swept_volume_error_m3']<1e-12,
        'jacobian_lower_bound': lower>0.05 and lower<=1.+1e-12,
        'reaction': metrics['reaction_error_n']<1e-10,
        'free_momentum': metrics['free_momentum_error_n']<1e-10,
        'global_momentum': metrics['global_momentum_error_n']<1e-10,
        'independent_energy':metrics['maximum_energy_term_difference_j']<1e-10 and metrics['maximum_power_term_difference_w']<1e-10 and abs(metrics['fluid_discrete_energy_balance_j'])<1e-10,
        'nonzero_energy_drivers':abs(metrics['body_force_power_w'])>1e-5 and abs(metrics['traction_power_w'])>1e-5 and abs(metrics['nonlinear_convection_power_w'])>1e-5,
        'nonaffine_endpoint': metrics['nonaffine_endpoint_velocity_error_m_s']<1e-12 and metrics['nonaffine_endpoint_position_error_m']<1e-12,
        'nonaffine_swept_volume': metrics['nonaffine_swept_error_m3']<1e-12 and metrics['nonaffine_reported_swept_error_m3']<1e-12,
        'nonaffine_degree_six_bound': metrics['nonaffine_high_order_coefficient']>1e-8 and metrics['nonaffine_jacobian_lower_bound']>0.05 and metrics['nonaffine_jacobian_lower_bound']<=metrics['nonaffine_jacobian_exact_minimum']+1e-10,
    }
    checks = {k:bool(v) for k,v in checks.items()}
    result = {'schema':'tetra-ale-quadratic-audit-v1', 'status':'passed' if all(checks.values()) else 'failed',
              'checks':checks, 'metrics':metrics,
              'limitations':'One synthetic affine accelerated nonlinear fluid step and one nonaffine mesh motion; no anatomy, coupled temporal-energy proof, or clinical validation.'}
    with Path(sys.argv[2]).open('x') as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
        stream.write('\n')
    print(json.dumps(result),flush=True)
    return 0 if all(checks.values()) else 1


if __name__ == '__main__':
    raise SystemExit(main())
