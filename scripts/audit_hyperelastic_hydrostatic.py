#!/usr/bin/env python3
"""Independently reassemble finite-strain solid equilibrium in a hydrostatic trace."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def field(data, name, shape):
    value = np.asarray(data[name], dtype=float)
    if value.shape != shape or not np.isfinite(value).all():
        raise ValueError(f'invalid {name}')
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('trace', type=Path)
    parser.add_argument('new_audit', type=Path)
    args = parser.parse_args()
    raw = args.trace.read_bytes()
    data = json.loads(raw)
    if (data.get('schema') != 'heart-finite-hydrostatic-objective-v1'
            or data.get('young_pa') != 1000. or data.get('poisson') != 0.3
            or data.get('density_kg_m3') != 1000. or data.get('pressure_pa') != 0.2):
        raise ValueError('unexpected fixture parameters')
    x = np.asarray(data['solid_points'], dtype=float)
    cells = np.asarray(data['solid_cells'], dtype=np.int64)
    if x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all() or cells.ndim != 2 or cells.shape[1] != 4:
        raise ValueError('invalid reference mesh')
    n = len(x)
    if np.any(cells < 0) or np.any(cells >= n):
        raise ValueError('invalid cell indices')
    fixed = np.zeros((n, 3), dtype=bool)
    for vertex, axis in data['fixed_dofs']:
        if type(vertex) is not int or type(axis) is not int or not 0 <= vertex < n or not 0 <= axis < 3 or fixed[vertex, axis]:
            raise ValueError('invalid constraint')
        fixed[vertex, axis] = True
    if not fixed.any() or fixed.all():
        raise ValueError('invalid free degrees of freedom')
    displacement = field(data, 'displacement_m', (n, 3))
    acceleration = field(data, 'acceleration_m_s2', (n, 3))
    force = field(data, 'force_n', (n, 3))
    saved_mass = field(data, 'mass_kg', (n,))
    if np.any(displacement[fixed] != 0) or np.any(acceleration[fixed] != 0):
        raise ValueError('fixed state is nonzero')
    matrix = np.transpose(x[cells[:, 1:]] - x[cells[:, :1]], (0, 2, 1))
    determinant = np.linalg.det(matrix)
    if not np.isfinite(determinant).all() or np.any(np.abs(determinant) < 1e-15):
        raise ValueError('degenerate tetrahedron')
    inverse = np.linalg.inv(matrix)
    gradients = np.concatenate((-inverse.sum(axis=1, keepdims=True), inverse), axis=1)
    volume = np.abs(determinant) / 6
    mass = np.zeros(n)
    for a in range(4):
        np.add.at(mass, cells[:, a], data['density_kg_m3'] * volume / 4)
    mass_error = float(np.max(np.abs(mass - saved_mass)))
    deformation = np.eye(3) + np.einsum('nai,naj->nij', displacement[cells[:, 1:]] - displacement[cells[:, :1]], inverse)
    jacobian = np.linalg.det(deformation)
    if not np.isfinite(jacobian).all() or np.any(jacobian <= 0):
        raise ValueError('invalid deformation')
    inverse_transpose = np.transpose(np.linalg.inv(deformation), (0, 2, 1))
    invariant = np.sum(deformation * deformation, axis=(1, 2))
    young, nu = data['young_pa'], data['poisson']
    mu, bulk = young / (2 * (1 + nu)), young / (3 * (1 - 2 * nu))
    stress = mu * jacobian[:, None, None]**(-2/3) * (deformation - invariant[:, None, None] * inverse_transpose / 3)
    stress += bulk * (jacobian - 1)[:, None, None] * inverse_transpose
    internal = np.zeros((n, 3))
    for a in range(4):
        np.add.at(internal, cells[:, a], volume[:, None] * np.einsum('nij,nj->ni', stress, gradients[:, a]))
    residual = force - internal - mass[:, None] * acceleration
    balance = float(np.max(np.abs(residual[~fixed])))
    equilibrium = float(np.max(np.abs((force - internal)[~fixed])))
    recorded = data['maximum_free_force_residual_n']
    if (not np.isfinite(recorded) or mass_error > 1e-12 or balance > 1e-10
            or equilibrium > 1.01e-9 or abs(equilibrium - recorded) > 1e-10
            or not np.any(np.abs(displacement) > 1e-12)):
        raise ValueError('finite-strain equilibrium audit failed')
    report = {'schema': 'heart-finite-hydrostatic-solid-audit-v1', 'trace_sha256': hashlib.sha256(raw).hexdigest(),
              'checks_passed': True, 'maximum_mass_error_kg': mass_error,
              'maximum_dynamic_balance_error_n': balance, 'maximum_free_equilibrium_residual_n': equilibrium,
              'minimum_jacobian': float(np.min(jacobian)), 'solid_vertices': n, 'solid_cells': len(cells),
              'scope': 'Independent finite-strain solid force and mass reassembly; not an independent fluid/interface, spatial convergence, cross-solver or clinical validation.'}
    with args.new_audit.open('x') as out:
        json.dump(report, out, indent=2, sort_keys=True, allow_nan=False)
        out.write('\n')


if __name__ == '__main__':
    main()
