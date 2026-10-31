#!/usr/bin/env python3
"""Check provisional progress output against a completed coupled-run artifact."""
import json
import math
import re
import sys
from pathlib import Path

NUMBER = r'[-+0-9.eE]+'
PATTERN = re.compile(
    rf'^provisional step (\d+) \(nominal (\d+)\), time ({NUMBER}) s, dt ({NUMBER}) s, '
    rf'pressure residual ({NUMBER}) Pa, max speed ({NUMBER}) m/s, '
    rf'max solid displacement ({NUMBER}) m, min mesh Jacobian ratio ({NUMBER})$'
)


def norm3(v):
    return math.hypot(*v)


def close(actual, expected, relative, absolute):
    return math.isclose(actual, expected, rel_tol=relative, abs_tol=absolute)


def audit(log_path, run_path):
    run = json.loads(Path(run_path).read_text())
    rows = []
    for line in Path(log_path).read_text().splitlines():
        if not line.startswith('provisional step '):
            continue
        match = PATTERN.fullmatch(line)
        if not match:
            raise ValueError('invalid provisional progress line')
        step, nominal, *numbers = match.groups()
        values = list(map(float, numbers))
        if not all(math.isfinite(v) and v >= 0 for v in values) or values[-1] <= 0:
            raise ValueError('invalid progress value')
        rows.append((int(step), int(nominal), *values))
    steps = run['steps']
    frames = run['wall_shear']['history_frames'][1:]
    if not rows or len(rows) != len(steps) or len(rows) != len(frames):
        raise ValueError('progress and recorded step counts differ')
    max_speed_error = 0.0
    for i, (row, step, frame) in enumerate(zip(rows, steps, frames), start=1):
        index, nominal, time, dt, pressure, speed, displacement, jacobian = row
        expected_speed = max(map(norm3, frame['velocity_m_s']), default=0.0)
        if index != i or nominal <= 0 or not close(time, step['time_s'], 0, 5.1e-10):
            raise ValueError('step time or index mismatch')
        if not close(dt, step['dt_s'], 0, 5.1e-10):
            raise ValueError('step duration mismatch')
        if not close(pressure, step['maximum_pressure_residual_pa'], 5.1e-4, 1e-20):
            raise ValueError('pressure residual mismatch')
        if not close(speed, expected_speed, 5.1e-7, 1e-15):
            raise ValueError('maximum speed mismatch')
        max_speed_error = max(max_speed_error, abs(speed - expected_speed))
    displacement = max(map(norm3, run['final']['solid_displacement_m']), default=0.0)
    if not close(rows[-1][-2], displacement, 5.1e-7, 1e-15):
        raise ValueError('final solid displacement mismatch')
    return {'checks_passed': True, 'steps': len(rows), 'maximum_speed_rounding_error_m_s': max_speed_error,
            'final_solid_displacement_m': displacement,
            'scope': 'Progress values checked against the completed synthetic run; the per-step Jacobian ratio is checked for finiteness and positivity only.'}


if __name__ == '__main__':
    result = audit(sys.argv[1], sys.argv[2])
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('audited', result['steps'], 'provisional records')
