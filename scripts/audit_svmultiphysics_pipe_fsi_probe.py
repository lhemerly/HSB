#!/usr/bin/env python3
"""Independently reassemble the converted pipe solid and interface ledger."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_hyperelastic_matching_fsi import interface_operator, transfer, vector


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('trace', type=Path)
    parser.add_argument('new_audit', type=Path)
    args = parser.parse_args()
    raw = args.trace.read_bytes()
    d = json.loads(raw)
    if (d.get('schema') != 'heart-svmultiphysics-pipe-fsi-probe-v1'
            or d.get('completed') is not True or d.get('external_solver_comparison') is not False
            or d.get('physical_units_verified') is not False
            or d.get('dt') != 1e-4 or d.get('density') != 1.0
            or d.get('young_modulus') != 1e7 or d.get('poisson_ratio') != 0.3):
        raise ValueError('unexpected probe configuration or incomplete trace')
    expected_iterations = {'fixed': 20, 'aitken': 30, 'multisecant': 30, 'filtered_multisecant': 30, 'multisecant_50': 50, 'multisecant_80': 80}.get(d.get('coupling_method'))
    if expected_iterations is None or d.get('maximum_iterations') != expected_iterations:
        raise ValueError('unexpected coupling iteration budget')
    points = vector(d['solid_points'], (d['solid_vertices'], 3))
    cells = np.asarray(d['solid_cells'], dtype=np.int64)
    n, fluid_n = len(points), d['fluid_nodes']
    if (cells.shape != (d['solid_cells_count'], 4) or np.any(cells < 0)
            or np.any(cells >= n) or d['solid_time'] != d['dt']):
        raise ValueError('invalid mesh or time')
    if len(d['interface_faces']) != d['interface_faces_count']:
        raise ValueError('interface count')
    rows, edges = interface_operator(d['interface_faces'], fluid_n, n)
    matrix = np.transpose(points[cells[:, 1:]] - points[cells[:, :1]], (0, 2, 1))
    determinant = np.linalg.det(matrix)
    if not np.isfinite(determinant).all() or np.any(np.abs(determinant) < 1e-15):
        raise ValueError('degenerate solid')
    inverse = np.linalg.inv(matrix)
    gradients = np.concatenate((-inverse.sum(axis=1, keepdims=True), inverse), axis=1)
    volume = np.abs(determinant) / 6
    mass = np.zeros(n)
    for a in range(4):
        np.add.at(mass, cells[:, a], d['density'] * volume / 4)
    mass_error = float(np.max(np.abs(mass - vector(d['lumped_mass'], (n,)))))
    fixed = np.zeros((n, 3), dtype=bool)
    for vertex, axis in d['fixed_dofs']:
        if vertex < 0 or vertex >= n or axis != 2 or fixed[vertex, axis]:
            raise ValueError('invalid fixed degree of freedom')
        fixed[vertex, axis] = True
    if len(d['fixed_dofs']) != d['fixed_dof_count'] or not fixed.any():
        raise ValueError('invalid constraint count')
    u, v, a, force = (vector(d[name], (n, 3)) for name in
                       ('solid_displacement', 'solid_velocity', 'solid_acceleration', 'solid_force'))
    fluid = vector(d['fluid_velocity'], (fluid_n, 3))
    vector(d['fluid_pressure'], (d['fluid_vertices'],))
    reaction = vector(d['stage_reaction'], (fluid_n, 3))
    f = np.eye(3) + np.einsum('nai,naj->nij', u[cells[:, 1:]] - u[cells[:, :1]], inverse)
    jacobian = np.linalg.det(f)
    if np.any(jacobian <= 0) or not np.isfinite(jacobian).all():
        raise ValueError('inverted solid')
    inverse_transpose = np.transpose(np.linalg.inv(f), (0, 2, 1))
    invariant = np.sum(f*f, axis=(1, 2))
    e, nu = d['young_modulus'], d['poisson_ratio']
    mu, bulk = e / (2 * (1 + nu)), e / (3 * (1 - 2 * nu))
    stress = mu * jacobian[:, None, None]**(-2/3) * (f - invariant[:, None, None]*inverse_transpose/3)
    stress += bulk * (jacobian-1)[:, None, None] * inverse_transpose
    internal = np.zeros((n, 3))
    for k in range(4):
        np.add.at(internal, cells[:, k], volume[:, None] * np.einsum('nij,nj->ni', stress, gradients[:, k]))
    residual = force - internal - mass[:, None] * a
    equilibrium = float(np.linalg.norm(residual[~fixed]))
    transfer_error = float(np.max(np.abs(transfer(reaction, rows, edges, n) - force)))
    displacement_error = float(np.max(np.abs(u - 0.25*d['dt']**2*a)))
    velocity_error = float(np.max(np.abs(v - 0.5*d['dt']*a)))
    fixed_error = float(max(np.max(np.abs(u[fixed])), np.max(np.abs(v[fixed])), np.max(np.abs(a[fixed]))))
    u_max = float(np.max(np.abs(u)))
    v_max = float(np.max(np.abs(fluid)))
    force_max = float(np.max(np.abs(force)))
    diag = d['diagnostics']
    numeric = [diag[k] for k in ('displacement_residual', 'pressure_iteration_change', 'wall_velocity_mismatch',
        'solid_energy_residual', 'interface_power_residual', 'energy_balance_residual', 'energy_balance_scale',
        'minimum_mesh_jacobian_ratio', 'fluid_algebraic_residual')]
    if (not np.isfinite(numeric).all() or not 1 <= diag['iterations'] <= expected_iterations
            or not 0 <= diag['displacement_residual'] <= 1e-9
            or not 0 <= diag['pressure_iteration_change'] <= 5
            or not 0 <= diag['wall_velocity_mismatch'] <= 1e-4
            or diag['minimum_mesh_jacobian_ratio'] <= 0
            or not 0 <= diag['fluid_algebraic_residual'] <= 1e-8
            or abs(diag['energy_balance_residual']) > 1e-8 + 1e-3*diag['energy_balance_scale']
            or mass_error > 1e-10 or fixed_error != 0 or equilibrium >= 1e-4 or transfer_error >= 1e-7
            or displacement_error >= 1e-12 or velocity_error >= 1e-8
            or min(u_max, v_max, force_max) <= 1e-12):
        raise ValueError('independent coupled probe gate failed')
    report = {'schema':'heart-svmultiphysics-pipe-fsi-probe-audit-v1',
              'trace_sha256':hashlib.sha256(raw).hexdigest(), 'checks_passed':True,
              'maximum_mass_error':mass_error, 'free_solid_equilibrium_norm':equilibrium,
              'maximum_transferred_force_error':transfer_error, 'maximum_newmark_displacement_error':displacement_error,
              'maximum_newmark_velocity_error':velocity_error, 'minimum_solid_jacobian':float(jacobian.min()),
              'maximum_solid_displacement':u_max, 'maximum_fluid_velocity':v_max,
              'maximum_solid_force':force_max, 'external_solver_comparison':False, 'clinical_validation':False}
    with args.new_audit.open('x') as out:
        json.dump(report, out, indent=2, sort_keys=True, allow_nan=False)
        out.write('\n')


if __name__ == '__main__':
    main()
