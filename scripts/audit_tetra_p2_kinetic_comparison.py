#!/usr/bin/env python3
"""Compare source-pinned matched synthetic kinetic-boundary runs."""
import json
import sys
from pathlib import Path


def audit(first_path, second_path):
    a = json.loads(Path(first_path).read_text())
    b = json.loads(Path(second_path).read_text())
    initial_keys = ('vertices', 'cells', 'velocity', 'pressure', 'body_force',
                    'traction_offsets_pa', 'circuit_volumes_m3', 'kinetic_pressure_faces')
    final_keys = ('fluid_velocity_m_s', 'fluid_pressure_pa', 'fluid_vertices_m',
                  'solid_displacement_m', 'solid_velocity_m_s', 'circuit_pressures_pa',
                  'circuit_volumes_m3', 'time_s')
    initial = {key: a['initial'][key] == b['initial'][key] for key in initial_keys}
    final = {key: a['final'][key] == b['final'][key] for key in final_keys}
    checks = {'initial_fields_identical': all(initial.values()), 'final_fields_identical': all(final.values()),
              'steps_identical': a['steps'] == b['steps'],
              'recorded_frames_identical': a['wall_shear']['history_frames'] == b['wall_shear']['history_frames'],
              'retry_ledgers_identical': a['retry'] == b['retry']}
    if not all(checks.values()):
        raise ValueError(f'matched kinetic runs differ: {checks}')
    return {'checks_passed': True, 'checks': checks, 'initial_fields': initial, 'final_fields': final,
            'scope': 'Exact comparison of two specified synthetic runs; it is not a general equivalence or accuracy proof.'}


if __name__ == '__main__':
    result = audit(sys.argv[1], sys.argv[2])
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('matched kinetic runs are identical')
