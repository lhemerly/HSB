#!/usr/bin/env python3
"""Compare three P2 solutions at one common set of reference coordinates."""
import json
import sys
from pathlib import Path

import numpy as np
from audit_tetra_p2_spatial_comparison import audit, interpolate, reference_nodes


def compare(paths):
    if len(paths) != 3:
        raise ValueError('expected three completed cases')
    # Validate the shared configurations and the different-mesh interpolation.
    pair_checks = [audit(paths[0], paths[1]), audit(paths[1], paths[2])]
    data = [json.loads(Path(path).read_text()) for path in paths]
    finest = data[-1]['initial']
    velocity_points = reference_nodes(finest)
    pressure_points = finest['reference_vertices']
    velocities, pressures, positions = [], [], []
    for case in data:
        initial, final = case['initial'], case['final']
        u, _, _ = interpolate(initial, final['fluid_velocity_m_s'], final['fluid_pressure_pa'],
                              final['fluid_vertices_m'], velocity_points)
        _, p, x = interpolate(initial, final['fluid_velocity_m_s'], final['fluid_pressure_pa'],
                              final['fluid_vertices_m'], pressure_points)
        velocities.append(u)
        pressures.append(p)
        positions.append(x)
    differences = {}
    for name, values in (('velocity_max_abs_m_s', velocities), ('pressure_max_abs_pa', pressures),
                         ('deformed_vertex_max_abs_m', positions)):
        differences[name] = [float(np.max(np.abs(values[i] - values[i + 1]))) for i in (0, 1)]
    return {'checks_passed': True, 'time_s': data[-1]['final']['time_s'],
            'cells': [len(d['initial']['cells']) for d in data], 'successive_differences': differences,
            'pair_checks': pair_checks,
            'scope': 'All fields sampled at the finest mesh reference nodes; current meshes differ. Verify traction profiles independently. Successive differences are not exact errors, a proof of convergence, or clinical validation.'}


if __name__ == '__main__':
    result = compare(sys.argv[2:])
    Path(sys.argv[1]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('compared three fields on common reference points')
