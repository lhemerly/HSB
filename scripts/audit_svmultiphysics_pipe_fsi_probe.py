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
    parser.add_argument('--previous', type=Path)
    args = parser.parse_args()
    raw = args.trace.read_bytes()
    d = json.loads(raw)
    if (d.get('schema') != 'heart-svmultiphysics-pipe-fsi-probe-v1'
            or d.get('completed') is not True or d.get('external_solver_comparison') is not False
            or d.get('physical_units_verified') is not False
            or d.get('dt') != 1e-4 or d.get('density') != 1.0
            or d.get('young_modulus') != 1e7 or d.get('poisson_ratio') != 0.3):
        raise ValueError('unexpected probe configuration or incomplete trace')
    backflow_methods = ('multisecant_backflow_80', 'multisecant_backflow_continuity_80')
    backflow = d.get('coupling_method') in backflow_methods
    nonlinear = d.get('coupling_method') in ('multisecant_nonlinear_80', *backflow_methods)
    filtered_methods = ('filtered_continuity_80', 'reused_filtered_continuity_80')
    continuity = d.get('coupling_method') in ('multisecant_continuity_80', 'multisecant_backflow_continuity_80', *filtered_methods)
    strict = d.get('coupling_method') == 'multisecant_strict_80' or continuity
    if d.get('coupling_method') in filtered_methods:
        if (type(d.get('filtered_history_reused')) is not bool
                or d['filtered_history_reused'] != (d['coupling_method'] == 'reused_filtered_continuity_80')
                or type(d.get('filtered_history_depth')) is not int or d['filtered_history_depth'] != 6
                or type(d.get('filtered_history_tolerance')) not in (int, float)
                or d['filtered_history_tolerance'] != 1e-3):
            raise ValueError('unexpected filtered history configuration')
    expected_iterations = {'fixed': 20, 'aitken': 30, 'multisecant': 30, 'filtered_multisecant': 30, 'multisecant_50': 50, 'multisecant_80': 80, 'multisecant_strict_80': 80, 'multisecant_continuity_80': 80, 'filtered_continuity_80': 80, 'reused_filtered_continuity_80': 80, 'multisecant_nonlinear_80': 80, 'multisecant_backflow_80': 80, 'multisecant_backflow_continuity_80': 80}.get(d.get('coupling_method'))
    if expected_iterations is None or d.get('maximum_iterations') != expected_iterations:
        raise ValueError('unexpected coupling iteration budget')
    if strict:
        if (type(d.get('absolute_displacement_tolerance_m')) not in (int, float)
                or type(d.get('relative_displacement_tolerance')) not in (int, float)
                or d.get('absolute_displacement_tolerance_m') != 1e-9
                or d.get('relative_displacement_tolerance') != 0.
                or d.get('warm_start') is not (not nonlinear) or d.get('multisecant_step_limit') != 0.5
                or d.get('fluid_sparse_relative_tolerance') != (1e-11 if continuity else 1e-9)):
            raise ValueError('unexpected strict coupling configuration')
    elif any(key in d for key in ('absolute_displacement_tolerance_m', 'relative_displacement_tolerance')):
        raise ValueError('unexpected strict coupling metadata')
    if continuity:
        if (type(d.get('weak_continuity_absolute')) not in (int, float)
                or type(d.get('weak_continuity_relative')) not in (int, float)
                or d.get('weak_continuity_absolute') != 1e-10 or d.get('weak_continuity_relative') != 1e-7):
            raise ValueError('unexpected continuity gate configuration')
    elif any(key in d for key in ('weak_continuity_absolute', 'weak_continuity_relative')):
        raise ValueError('unexpected continuity gate metadata')
    if nonlinear:
        if (d.get('fluid_mode') != 'nonlinear' or d.get('warm_start') is not False
                or d.get('nonlinear_maximum_solves') != 10
                or d.get('nonlinear_absolute_defect') != 1e-15
                or d.get('nonlinear_relative_defect') != 1e-6
                or d.get('maximum_sparse_work') != 80_000_000_000_000
                or d.get('maximum_structural_cell_applications') != 16_000_000_000
                or d.get('maximum_harmonic_cell_applications') != 8_100_000_000
                or d.get('maximum_total_jacobian_subintervals') != 80_000_000):
            raise ValueError('unexpected nonlinear fluid configuration')
    elif d.get('fluid_mode', 'stokes') != 'stokes':
        raise ValueError('unexpected fluid mode')
    if backflow:
        faces = d.get('backflow_faces')
        if (d.get('backflow_coefficient') != 0.2 or d.get('backflow_boundary_tag') != 'start'
                or not isinstance(faces, list) or not faces or d.get('backflow_face_count') != len(faces)
                or any(type(face) is not int or face < 0 for face in faces)
                or faces != sorted(set(faces))):
            raise ValueError('unexpected backflow configuration')
    elif any(key in d for key in ('backflow_coefficient', 'backflow_boundary_tag', 'backflow_face_count', 'backflow_faces')):
        raise ValueError('unexpected backflow metadata')
    step_index = d.get('step_index', 1)
    if type(step_index) is not int or not 1 <= step_index <= 5:
        raise ValueError('invalid sequence step')
    if (step_index == 1) != (args.previous is None):
        raise ValueError('previous trace required only after first step')
    points = vector(d['solid_points'], (d['solid_vertices'], 3))
    cells = np.asarray(d['solid_cells'], dtype=np.int64)
    n, fluid_n = len(points), d['fluid_nodes']
    if (cells.shape != (d['solid_cells_count'], 4) or np.any(cells < 0)
            or np.any(cells >= n) or not np.isclose(d['solid_time'], step_index*d['dt'], rtol=1e-12, atol=0)):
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
    old_names = ('old_solid_displacement', 'old_solid_velocity', 'old_solid_acceleration', 'old_solid_force')
    previous_sha = None
    if step_index == 1:
        if 'step_index' in d and any(name not in d for name in old_names):
            raise ValueError('missing first solid state')
        old = tuple(vector(d[name], (n, 3)) if name in d else np.zeros((n, 3)) for name in old_names)
        if any(np.any(value != 0) for value in old):
            raise ValueError('first step must start from rest')
    else:
        previous_raw = args.previous.read_bytes()
        previous = json.loads(previous_raw)
        if (previous.get('schema') != d['schema'] or previous.get('completed') is not True
                or previous.get('physical_units_verified') is not False
                or previous.get('external_solver_comparison') is not False
                or previous.get('step_index', 1) != step_index - 1
                or not np.isclose(previous.get('solid_time', float('nan')), (step_index-1)*d['dt'], rtol=1e-12, atol=0)):
            raise ValueError('invalid previous trace or time')
        for key in ('dt', 'density', 'young_modulus', 'poisson_ratio', 'solid_vertices', 'solid_cells_count',
                    'fluid_vertices', 'fluid_cells', 'fluid_nodes', 'solid_points', 'solid_cells', 'fixed_dofs',
                    'fixed_dof_count', 'lumped_mass', 'interface_faces', 'interface_faces_count',
                    'coupling_method', 'maximum_iterations', 'warm_start', 'fluid_sparse_relative_tolerance',
                    'fluid_reference_points', 'fluid_mode', 'nonlinear_maximum_solves',
                    'nonlinear_absolute_defect', 'nonlinear_relative_defect', 'maximum_sparse_work',
                    'maximum_structural_cell_applications', 'maximum_harmonic_cell_applications',
                    'maximum_total_jacobian_subintervals', 'backflow_coefficient', 'backflow_boundary_tag',
                    'backflow_face_count', 'backflow_faces', 'absolute_displacement_tolerance_m',
                    'relative_displacement_tolerance', 'weak_continuity_absolute', 'weak_continuity_relative',
                    'filtered_history_reused', 'filtered_history_depth', 'filtered_history_tolerance'):
            if previous.get(key) != d.get(key):
                raise ValueError('previous trace configuration mismatch')
        old = tuple(vector(d[name], (n, 3)) for name in old_names)
        for value, name in zip(old, ('solid_displacement', 'solid_velocity', 'solid_acceleration', 'solid_force')):
            if not np.array_equal(value, vector(previous[name], (n, 3))):
                raise ValueError('previous solid state mismatch')
        previous_sha = hashlib.sha256(previous_raw).hexdigest()
    old_u, old_v, old_a, _ = old
    if any(np.any(value[fixed] != 0) for value in old[:3]):
        raise ValueError('previous constrained state mismatch')
    fluid = vector(d['fluid_velocity'], (fluid_n, 3))
    vector(d['fluid_pressure'], (d['fluid_vertices'],))
    if 'step_index' in d:
        if (not np.isclose(d.get('old_fluid_time', float('nan')), (step_index-1)*d['dt'], rtol=1e-12, atol=1e-15)
                or not np.isclose(d.get('endpoint_fluid_time', float('nan')), step_index*d['dt'], rtol=1e-12, atol=0)):
            raise ValueError('fluid state time mismatch')
        fluid_vertices = d['fluid_vertices']
        reference_points = vector(d['fluid_reference_points'], (fluid_vertices, 3))
        old_velocity = vector(d['old_fluid_velocity'], (fluid_n, 3))
        old_pressure = vector(d['old_fluid_pressure'], (fluid_vertices,))
        old_momentum = vector(d['old_fluid_momentum_residual'], (fluid_n, 3))
        old_points = vector(d['old_fluid_points'], (fluid_vertices, 3))
        vector(d['endpoint_fluid_momentum_residual'], (fluid_n, 3))
        endpoint_points = vector(d['endpoint_fluid_points'], (fluid_vertices, 3))
        has_mesh_velocity = 'initial_mesh_velocity' in d or 'endpoint_mesh_velocity' in d
        if has_mesh_velocity:
            if 'initial_mesh_velocity' not in d or 'endpoint_mesh_velocity' not in d:
                raise ValueError('both quadratic mesh velocities are required')
            initial_mesh_velocity = vector(d['initial_mesh_velocity'], (fluid_vertices, 3))
            endpoint_mesh_velocity = vector(d['endpoint_mesh_velocity'], (fluid_vertices, 3))
            kinematic_error = np.max(np.abs(initial_mesh_velocity + endpoint_mesh_velocity
                                             - 2*(endpoint_points-old_points)/d['dt']))
            kinematic_scale = max(1., float(np.max(np.abs(initial_mesh_velocity))), float(np.max(np.abs(endpoint_mesh_velocity))))
            if kinematic_error > 1e-8*kinematic_scale:
                raise ValueError('quadratic mesh velocity mismatch')
            if step_index == 1 and np.any(initial_mesh_velocity != 0):
                raise ValueError('first mesh velocity must start from rest')
        if step_index == 1:
            if (np.any(old_velocity != 0) or np.any(old_pressure != 0) or np.any(old_momentum != 0)
                    or not np.array_equal(old_points, reference_points)):
                raise ValueError('first fluid state mismatch')
        else:
            for value, key, shape in (
                (old_velocity, 'fluid_velocity', (fluid_n, 3)),
                (old_pressure, 'fluid_pressure', (fluid_vertices,)),
                (old_momentum, 'endpoint_fluid_momentum_residual', (fluid_n, 3)),
                (old_points, 'endpoint_fluid_points', (fluid_vertices, 3)),
            ):
                if not np.array_equal(value, vector(previous[key], shape)):
                    raise ValueError('previous fluid state mismatch')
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
    displacement_error = float(np.max(np.abs(u - old_u - d['dt']*old_v - 0.25*d['dt']**2*(old_a+a))))
    velocity_error = float(np.max(np.abs(v - old_v - 0.5*d['dt']*(old_a+a))))
    fixed_error = float(max(np.max(np.abs(u[fixed])), np.max(np.abs(v[fixed])), np.max(np.abs(a[fixed]))))
    u_max = float(np.max(np.abs(u)))
    v_max = float(np.max(np.abs(fluid)))
    force_max = float(np.max(np.abs(force)))
    diag = d['diagnostics']
    reconstructed_displacement_residual = None
    if strict:
        guess = vector(d['final_coupling_guess'], (n, 3))
        reconstructed_displacement_residual = float(np.max(np.abs(u - guess)))
        reported = diag.get('displacement_residual')
        if (type(reported) not in (int, float) or not np.isfinite(reported)
                or reconstructed_displacement_residual > 1e-9
                or abs(reconstructed_displacement_residual - reported) > 1e-15):
            raise ValueError('independent displacement residual gate failed')
    if nonlinear:
        defect, scale, solves = diag.get('nonlinear_defect'), diag.get('nonlinear_scale'), diag.get('nonlinear_solves')
        if (type(solves) is not int or not 1 <= solves <= 10
                or type(defect) not in (int, float) or type(scale) not in (int, float)
                or not np.isfinite([defect, scale]).all() or scale < 0 or defect < 0
                or defect > 1e-15 + 1e-6*scale):
            raise ValueError('nonlinear fluid convergence gate failed')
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
    if previous_sha is not None:
        report['step_index'] = step_index
        report['previous_trace_sha256'] = previous_sha
    if nonlinear:
        report['fluid_mode'] = 'nonlinear'
        report['nonlinear_solve_count'] = solves
        report['reported_nonlinear_defect'] = defect
        report['reported_nonlinear_scale'] = scale
    if backflow:
        report['backflow_coefficient'] = 0.2
        report['backflow_boundary_tag'] = 'start'
    if strict:
        report['absolute_displacement_tolerance_m'] = 1e-9
        report['relative_displacement_tolerance'] = 0.
        report['reconstructed_displacement_residual'] = reconstructed_displacement_residual
    if continuity:
        report['weak_continuity_absolute'] = 1e-10
        report['weak_continuity_relative'] = 1e-7
    with args.new_audit.open('x') as out:
        json.dump(report, out, indent=2, sort_keys=True, allow_nan=False)
        out.write('\n')


if __name__ == '__main__':
    main()
