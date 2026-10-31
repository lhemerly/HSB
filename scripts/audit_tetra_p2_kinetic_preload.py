#!/usr/bin/env python3
"""Independently reconstruct a matched kinetic-traction steady preload."""
import json
import sys
from pathlib import Path

import numpy as np
from audit_tetra_p2_reaction import integrate


def audit(path):
    data = json.loads(Path(path).read_text())['initial']
    if not data.get('kinetic_pressure_faces'):
        raise ValueError('no declared kinetic pressure faces')
    case = dict(data)
    case['initial_velocity'] = data['velocity']
    case['mesh_velocity'] = np.zeros_like(data['velocity'])
    low, _ = integrate(case, 6, mode='nonlinear')
    high, _ = integrate(case, 8, mode='nonlinear')
    actual = np.asarray(data['momentum_residual_n'])
    fixed = np.zeros(len(actual), dtype=bool)
    fixed[np.asarray(data['boundary_nodes'], dtype=int)] = True
    error = float(np.max(np.abs(high - actual)))
    free = float(np.max(np.abs(high[~fixed])))
    quadrature = float(np.max(np.abs(low - high)))
    if error >= 1e-14 or free >= 1e-12 or quadrature >= 1e-14:
        raise ValueError(f'preload reconstruction failed: {error}, {free}, {quadrature}')
    return {'checks_passed': True, 'maximum_momentum_reconstruction_error_n': error,
            'maximum_free_momentum_residual_n': free, 'quadrature_difference_n': quadrature,
            'scope': 'Independent initial steady fluid residual; no full-cycle or clinical validation.'}


if __name__ == '__main__':
    result = audit(sys.argv[1])
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('steady preload audit passed')
