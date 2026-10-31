#!/usr/bin/env python3
"""Independent finite-strain mass, force and Newmark audit for the pipe."""
import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('solid_vtu', type=Path)
    p.add_argument('fields', type=Path)
    p.add_argument('solver_report', type=Path)
    p.add_argument('new_audit', type=Path)
    args = p.parse_args()
    piece = ET.parse(args.solid_vtu).find('./UnstructuredGrid/Piece')
    points = np.fromstring(piece.find('./Points/DataArray').text, sep=' ').reshape(-1, 3)
    nodes = {x.get('Name'): x for x in piece.findall('./Cells/DataArray')}
    cells = np.fromstring(nodes['connectivity'].text, dtype=np.int64, sep=' ').reshape(-1, 4)
    if (points.shape != (int(piece.get('NumberOfPoints')), 3)
            or cells.shape != (int(piece.get('NumberOfCells')), 4)
            or np.any(cells < 0) or np.any(cells >= len(points)) or not np.isfinite(points).all()):
        raise ValueError('mesh shape, indices or coordinates')
    fields, report = json.loads(args.fields.read_text()), json.loads(args.solver_report.read_text())
    if fields['schema'] != 'heart-svmultiphysics-solid-dynamics-fields-v1':
        raise ValueError('field schema')
    names = ('initial_velocity_m_s', 'displacement_m', 'velocity_m_s', 'acceleration_m_s2', 'endpoint_force_n')
    v0, u, velocity, acceleration, external = (np.asarray(fields[name], dtype=float) for name in names)
    mass = np.asarray(fields['lumped_mass_kg'], dtype=float)
    if any(x.shape != points.shape or not np.isfinite(x).all() for x in (v0, u, velocity, acceleration, external)):
        raise ValueError('vector field shape')
    if mass.shape != (len(points),) or not np.isfinite(mass).all():
        raise ValueError('mass shape')
    basis = np.transpose(points[cells[:, 1:]] - points[cells[:, :1]], (0, 2, 1))
    det = np.linalg.det(basis)
    if np.any(det <= 0):
        raise ValueError('reference orientation')
    inverse = np.linalg.inv(basis)
    gradients = np.concatenate((-inverse.sum(axis=1, keepdims=True), inverse), axis=1)
    volume = det / 6
    computed_mass = np.zeros(len(points))
    for a in range(4):
        np.add.at(computed_mass, cells[:, a], 1000.0 * volume / 4)
    deformation = np.eye(3) + np.einsum('nai,naj->nij', u[cells[:, 1:]] - u[cells[:, :1]], inverse)
    jacobian = np.linalg.det(deformation)
    if np.any(jacobian <= 0):
        raise ValueError('inverted deformation')
    q = np.transpose(np.linalg.inv(deformation), (0, 2, 1))
    invariant = np.sum(deformation * deformation, axis=(1, 2))
    mu, bulk = 1e6 / (2 * 1.3), 1e6 / (3 * 0.4)
    scale = jacobian ** (-2 / 3)
    stress = mu * scale[:, None, None] * (deformation - invariant[:, None, None] * q / 3)
    stress += bulk * (jacobian - 1)[:, None, None] * q
    energy_density = 0.5 * mu * (scale * invariant - 3) + bulk * (jacobian - np.log(jacobian) - 1)
    internal = np.zeros_like(points)
    for a in range(4):
        np.add.at(internal, cells[:, a], volume[:, None] * np.einsum('nij,nj->ni', stress, gradients[:, a]))
    exact_f = np.array([[1.002, 0.001, 0.0], [0.0, 0.9985, 0.0005], [0.0, 0.0, 1.001]])
    exact_j = float(np.linalg.det(exact_f))
    exact_q = np.linalg.inv(exact_f).T
    exact_invariant = float(np.sum(exact_f * exact_f))
    exact_stress = mu * exact_j ** (-2 / 3) * (exact_f - exact_invariant * exact_q / 3)
    exact_stress += bulk * (exact_j - 1) * exact_q
    expected_force = np.zeros_like(points)
    for a in range(4):
        np.add.at(expected_force, cells[:, a], volume[:, None] * np.einsum('ij,nj->ni', exact_stress, gradients[:, a]))
    expected_v = np.column_stack((0.2 * points[:, 0] + 0.1 * points[:, 1],
                                  -0.15 * points[:, 1] + 0.05 * points[:, 2], 0.1 * points[:, 2]))
    dt = 0.01
    max_initial_velocity_error = float(np.max(np.abs(v0 - expected_v)))
    max_displacement_error = float(np.max(np.abs(u - dt * expected_v)))
    max_velocity_error = float(np.max(np.abs(velocity - expected_v)))
    max_acceleration = float(np.max(np.abs(acceleration)))
    max_mass_difference = float(np.max(np.abs(mass - computed_mass)))
    max_force_difference = float(np.max(np.abs(external - expected_force)))
    force_tolerance = 1e-7 + 1e-10 * float(np.max(np.abs(expected_force)))
    equilibrium = float(np.linalg.norm(external - internal - computed_mass[:, None] * acceleration))
    newmark_u = float(np.max(np.abs(u - dt * v0 - 0.25 * dt * dt * acceleration)))
    newmark_v = float(np.max(np.abs(velocity - v0 - 0.5 * dt * acceleration)))
    initial_kinetic = float(0.5 * np.sum(computed_mass[:, None] * v0 * v0))
    final_kinetic = float(0.5 * np.sum(computed_mass[:, None] * velocity * velocity))
    strain = float(np.dot(volume, energy_density))
    work = float(0.5 * np.sum(external * u))
    energy_residual = final_kinetic + strain - initial_kinetic - work
    energy_scale = max(initial_kinetic, final_kinetic + strain, abs(work), 1.0)
    energy_difference = max(abs(initial_kinetic - report['initial_kinetic_energy_j']),
                            abs(final_kinetic - report['final_kinetic_energy_j']),
                            abs(strain - report['final_strain_energy_j']),
                            abs(work - report['external_work_j']),
                            abs(energy_residual - report['energy_residual_j']))
    if (max_initial_velocity_error >= 1e-12 or max_displacement_error >= 1e-8
            or max_velocity_error >= 1e-6 or max_acceleration >= 1e-4 or equilibrium >= 1e-3
            or max_mass_difference >= 1e-9 or max_force_difference >= force_tolerance
            or newmark_u >= 1e-12 or newmark_v >= 1e-10
            or energy_difference >= 1e-8 * energy_scale or abs(energy_residual) > max(1e-6, 0.01*energy_scale)
            or not report['all_declared_checks_passed']):
        raise ValueError('independent solid dynamics audit failed')
    out = {'schema':'heart-svmultiphysics-solid-dynamics-audit-v1', 'points':len(points), 'cells':len(cells),
           'maximum_initial_velocity_error_m_s':max_initial_velocity_error,
           'maximum_displacement_error_m':max_displacement_error, 'maximum_velocity_error_m_s':max_velocity_error,
           'maximum_acceleration_m_s2':max_acceleration, 'maximum_mass_difference_kg':max_mass_difference,
           'maximum_force_difference_n':max_force_difference, 'force_tolerance_n':force_tolerance,
           'independent_equilibrium_residual_n':equilibrium, 'maximum_newmark_displacement_residual_m':newmark_u,
           'maximum_newmark_velocity_residual_m_s':newmark_v, 'maximum_energy_difference_j':energy_difference,
           'energy_residual_j':energy_residual, 'minimum_jacobian':float(jacobian.min()),
           'all_checks_passed':True, 'upstream_physical_units_verified':False,
           'external_solver_comparison':False, 'fsi_run':False}
    with args.new_audit.open('x') as stream:
        json.dump(out, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')


if __name__ == '__main__':
    main()
