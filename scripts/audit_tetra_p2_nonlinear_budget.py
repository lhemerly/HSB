#!/usr/bin/env python3
"""Compare matched short runs with different admitted nonlinear solve limits."""
import json
import sys
from pathlib import Path
from audit_tetra_p2_default_compatibility import same_bits


def audit(before_path, after_path):
    a = json.loads(Path(before_path).read_text())
    b = json.loads(Path(after_path).read_text())
    config_a, config_b = a['nonlinear_solver'], b['nonlinear_solver']
    if config_a['maximum_solves'] != 32 or config_b['maximum_solves'] != 64:
        raise ValueError('unexpected nonlinear solve limits')
    if any(config_a[k] != config_b[k] for k in ('method', 'relaxation', 'absolute_defect_n', 'relative_defect')):
        raise ValueError('nonlinear method or tolerances changed')
    keys = ('vertices', 'reference_vertices', 'cells', 'cell_nodes', 'boundary_faces', 'boundary_nodes',
            'traction_faces', 'kinetic_pressure_faces', 'velocity', 'pressure', 'momentum_residual_n',
            'body_force', 'traction_offsets_pa', 'circuit_volumes_m3', 'circuit_pressure_pa',
            'initial_solid_displacement_m', 'initial_solid_acceleration_m_s2')
    if any(not same_bits(a['initial'][k], b['initial'][k]) for k in keys):
        raise ValueError('initial physical fields differ')
    checks = {'steps_identical': same_bits(a['steps'], b['steps']),
              'frames_identical': same_bits(a['wall_shear']['history_frames'], b['wall_shear']['history_frames']),
              'final_fields_identical': same_bits(a['final'], b['final']),
              'fsi_evaluations_identical': a['usage']['fsi_evaluations'] == b['usage']['fsi_evaluations'],
              'conservative_sparse_admission_doubled': b['usage']['admitted_sparse_work'] == 2 * a['usage']['admitted_sparse_work']}
    if not all(checks.values()):
        raise ValueError(f'budget control differs: {checks}')
    return {'checks_passed': True, 'checks': checks, 'nonlinear_limits': [32, 64],
            'admitted_sparse_work': [a['usage']['admitted_sparse_work'], b['usage']['admitted_sparse_work']],
            'scope': 'Matched synthetic 20 ms control. Admitted sparse work is a conservative bound, not measured actual work.'}


if __name__ == '__main__':
    result = audit(sys.argv[1], sys.argv[2])
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('matched control fields unchanged; conservative bound doubled')
