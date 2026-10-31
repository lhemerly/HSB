#!/usr/bin/env python3
"""Independent NumPy reassembly of the finite-strain pipe patch."""
import argparse
from collections import Counter
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('solid_vtu', type=Path)
    p.add_argument('boundary_tags', type=Path)
    p.add_argument('fields', type=Path)
    p.add_argument('solver_report', type=Path)
    p.add_argument('new_audit', type=Path)
    args = p.parse_args()
    piece = ET.parse(args.solid_vtu).find('./UnstructuredGrid/Piece')
    points = np.fromstring(piece.find('./Points/DataArray').text, sep=' ').reshape(-1, 3)
    nodes = {x.get('Name'): x for x in piece.findall('./Cells/DataArray')}
    cells = np.fromstring(nodes['connectivity'].text, dtype=np.int64, sep=' ').reshape(-1, 4)
    if points.shape != (int(piece.get('NumberOfPoints')), 3) or cells.shape != (int(piece.get('NumberOfCells')), 4):
        raise ValueError('mesh shape')
    if np.any(cells < 0) or np.any(cells >= len(points)) or not np.isfinite(points).all():
        raise ValueError('mesh indices or coordinates')
    faces = Counter()
    for a, b, c, d in cells:
        for face in ((a, b, c), (a, b, d), (a, c, d), (b, c, d)):
            faces[tuple(sorted(map(int, face)))] += 1
    if not all(v in (1, 2) for v in faces.values()):
        raise ValueError('non-manifold mesh')
    actual_boundary = {key for key, count in faces.items() if count == 1}
    tags = json.loads(args.boundary_tags.read_text())
    tagged = [tuple(sorted(t)) for triangles in tags.values() for t in triangles]
    if len(tagged) != len(set(tagged)) or set(tagged) != actual_boundary:
        raise ValueError('boundary tags do not cover mesh')
    boundary = np.zeros(len(points), dtype=bool)
    boundary[np.asarray(tagged).reshape(-1)] = True
    fields = json.loads(args.fields.read_text())
    report = json.loads(args.solver_report.read_text())
    if fields['schema'] != 'heart-svmultiphysics-solid-patch-fields-v1':
        raise ValueError('field schema')
    u, saved_force, saved_reaction = (np.asarray(fields[name], dtype=float) for name in
                                     ('displacement_m', 'internal_force_n', 'reaction_force_n'))
    if any(a.shape != points.shape or not np.isfinite(a).all() for a in (u, saved_force, saved_reaction)):
        raise ValueError('field shape')
    matrix = np.transpose(points[cells[:, 1:]] - points[cells[:, :1]], (0, 2, 1))
    det = np.linalg.det(matrix)
    if np.any(det <= 0):
        raise ValueError('reference orientation')
    inverse = np.linalg.inv(matrix)
    gradients = np.concatenate((-inverse.sum(axis=1, keepdims=True), inverse), axis=1)
    du = u[cells[:, 1:]] - u[cells[:, :1]]
    deformation = np.eye(3) + np.einsum('nai,naj->nij', du, inverse)
    jacobian = np.linalg.det(deformation)
    if np.any(jacobian <= 0):
        raise ValueError('inverted deformation')
    inverse_transpose = np.transpose(np.linalg.inv(deformation), (0, 2, 1))
    invariant = np.sum(deformation * deformation, axis=(1, 2))
    young, nu = 1e6, 0.3
    mu = young / (2 * (1 + nu))
    bulk = young / (3 * (1 - 2 * nu))
    scale = jacobian ** (-2 / 3)
    stress = (mu * scale[:, None, None] *
              (deformation - invariant[:, None, None] * inverse_transpose / 3) +
              bulk * (jacobian - 1)[:, None, None] * inverse_transpose)
    energy_density = 0.5 * mu * (scale * invariant - 3) + bulk * (jacobian - np.log(jacobian) - 1)
    volume = det / 6
    force = np.zeros_like(points)
    for a in range(4):
        np.add.at(force, cells[:, a], volume[:, None] * np.einsum('nij,nj->ni', stress, gradients[:, a]))
    reaction = np.where(boundary[:, None], force, 0.0)
    expected_u = np.column_stack((0.02 * points[:, 0] + 0.01 * points[:, 1],
                                  -0.015 * points[:, 1] + 0.005 * points[:, 2],
                                  0.01 * points[:, 2]))
    max_u = float(np.max(np.abs(u - expected_u)))
    free_residual = float(np.linalg.norm(force[~boundary]))
    max_force_diff = float(np.max(np.abs(force - saved_force)))
    max_reaction_diff = float(np.max(np.abs(reaction - saved_reaction)))
    energy = float(np.dot(volume, energy_density))
    energy_diff = abs(energy - report['strain_energy_j']) / abs(energy)
    force_tolerance = 1e-7 + 1e-10 * float(np.max(np.abs(force)))
    if (max_u >= 1e-7 or free_residual >= 1e-5 or max_force_diff > force_tolerance
            or max_reaction_diff > force_tolerance or energy_diff >= 1e-10
            or not report['all_declared_checks_passed']):
        raise ValueError('independent patch audit failed')
    out = {'schema': 'heart-svmultiphysics-solid-patch-audit-v1', 'points': len(points), 'cells': len(cells),
           'boundary_vertices': int(boundary.sum()), 'maximum_displacement_component_error_m': max_u,
           'independent_free_residual_norm_n': free_residual, 'maximum_force_difference_n': max_force_diff,
           'maximum_reaction_difference_n': max_reaction_diff, 'force_tolerance_n': force_tolerance,
           'independent_energy_j': energy, 'relative_energy_difference': energy_diff,
           'minimum_jacobian': float(jacobian.min()), 'all_checks_passed': True,
           'upstream_physical_units_verified': False, 'external_solver_comparison': False}
    with args.new_audit.open('x') as stream:
        json.dump(out, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')


if __name__ == '__main__':
    main()
