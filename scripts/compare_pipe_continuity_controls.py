#!/usr/bin/env python3
"""Compare matched tight fixed-wall solves with and without the continuity gate."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def compare(control, gated):
    for data, mode, enabled in ((control, 'step_tight', False), (gated, 'step_continuity', True)):
        if (data.get('schema') != 'heart-svmultiphysics-pipe-fluid-probe-v1' or data.get('mode') != mode
                or data.get('physical_units_verified') is not False or data.get('external_solver_comparison') is not False
                or data.get('coupled_fsi') is not False or data.get('fluid_sparse_relative_tolerance') != 1e-11
                or data.get('weak_continuity_enabled') is not enabled or data.get('weak_continuity_absolute') != 1e-10
                or data.get('weak_continuity_relative') != 1e-7 or data.get('source_coordinate_scale_for_probe') != 1.
                or data.get('port_start_pressure') != 50_000. or data.get('port_end_pressure') != 0.
                or data.get('step', {}).get('dt') != 1e-4):
            raise ValueError('unexpected control configuration')
    for key in ('fluid_vertices', 'fluid_tetrahedra', 'velocity_nodes', 'port_faces'):
        if type(control.get(key)) is not int or control[key] <= 0 or control[key] != gated.get(key):
            raise ValueError('control mesh metadata mismatch')
    for key, shape in (('velocity', (control['velocity_nodes'], 3)), ('pressure', (control['fluid_vertices'],))):
        a, b = np.asarray(control['step'][key], dtype=float), np.asarray(gated['step'][key], dtype=float)
        if a.shape != shape or b.shape != shape or not np.isfinite(a).all() or not np.isfinite(b).all():
            raise ValueError('invalid solution field')
        if not np.array_equal(a, b):
            raise ValueError(f'{key} differs between controls')
    return {'checks_passed':True, 'velocity_and_pressure_exactly_equal':True,
            'scope':'Matched fixed-wall numerical controls only; not FSI, upstream or clinical validation.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('control', 'gated', 'new_report'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    report = compare(json.loads(args.control.read_bytes()), json.loads(args.gated.read_bytes()))
    report['schema'] = 'heart-pipe-continuity-controls-v1'
    report['control_sha256'] = hashlib.sha256(args.control.read_bytes()).hexdigest()
    report['gated_sha256'] = hashlib.sha256(args.gated.read_bytes()).hexdigest()
    with args.new_report.open('x') as output:
        json.dump(report, output, indent=2, sort_keys=True, allow_nan=False)
        output.write('\n')


if __name__ == '__main__':
    main()
