#!/usr/bin/env python3
"""Compare progress summaries from failed or incomplete synthetic runs."""
import json
import math
import sys
from pathlib import Path
from audit_tetra_p2_progress import PATTERN


def read(path):
    lines = Path(path).read_text().splitlines()
    rows = {}
    previous = -1
    for line in lines:
        if not line.startswith('provisional step '):
            continue
        m = PATTERN.fullmatch(line)
        if not m:
            raise ValueError('invalid progress line')
        index, nominal, *values = m.groups()
        time, dt, pressure, speed, displacement, jacobian = map(float, values)
        if not all(math.isfinite(v) and v >= 0 for v in (time, dt, pressure, speed, displacement, jacobian)) or dt <= 0 or jacobian <= 0:
            raise ValueError('nonfinite or invalid progress value')
        key = round(time * 1e9)
        if key <= previous:
            raise ValueError('time is not strictly increasing')
        previous = key
        rows[key] = {'step': int(index), 'nominal_steps': int(nominal), 'time_s': time,
                     'dt_s': dt, 'pressure_residual_pa': pressure, 'maximum_speed_m_s': speed,
                     'maximum_solid_displacement_m': displacement, 'minimum_step_jacobian_ratio': jacobian}
    if not rows:
        raise ValueError('no provisional rows')
    return rows, lines[-1] if lines else ''


def audit(paths):
    parsed = [read(p) for p in paths]
    times = sorted(set.intersection(*(set(rows) for rows, _ in parsed)))
    if not times:
        raise ValueError('no shared reported times')
    comparison = []
    for time in times:
        values = [rows[time] for rows, _ in parsed]
        comparison.append({'time_s': time / 1e9, 'maximum_speed_m_s': [r['maximum_speed_m_s'] for r in values],
                           'maximum_solid_displacement_m': [r['maximum_solid_displacement_m'] for r in values],
                           'dt_s': [r['dt_s'] for r in values]})
    return {'checks_passed': True, 'inputs': [str(Path(p).name) for p in paths],
            'terminal_log_lines': [last for _, last in parsed], 'shared_times': len(times),
            'last_common_time_s': times[-1] / 1e9, 'comparison': comparison,
            'scope': 'Rounded provisional diagnostic summaries only. Differences in maximum speed are not exact errors or a temporal-convergence proof; failed runs produced no committed trajectory.'}


if __name__ == '__main__':
    result = audit(sys.argv[2:])
    Path(sys.argv[1]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('compared', result['shared_times'], 'shared provisional times')
