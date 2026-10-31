#!/usr/bin/env python3
"""Summarize one synthetic P2 nonlinear failure without inferring convergence."""
import json
import math
import re
import sys
from pathlib import Path

PATTERN = re.compile(r'^TRACE_NONLINEAR time=(\S+) solve=(\d+) defect=(\S+) tolerance=(\S+) adv_vmax=(\S+) state_vmax=(\S+) dense_solves=(\d+)$')


def audit(path):
    lines = path.read_text(encoding='utf-8').splitlines()
    rows = []
    for line in lines:
        match = PATTERN.fullmatch(line)
        if not match:
            continue
        t, solve, defect, tolerance, adv, state, dense = match.groups()
        row = {'time_s': float(t), 'solve': int(solve), 'defect_n': float(defect),
               'tolerance_n': float(tolerance), 'advector_max_m_s': float(adv),
               'state_max_m_s': float(state), 'dense_solves': int(dense)}
        if not all(math.isfinite(row[k]) for k in ('time_s', 'defect_n', 'tolerance_n', 'advector_max_m_s', 'state_max_m_s')) or row['tolerance_n'] <= 0:
            raise ValueError('invalid nonlinear trace')
        rows.append(row)
    if not rows or [x['solve'] for x in rows] != list(range(1, len(rows) + 1)) or len({x['time_s'] for x in rows}) != 1:
        raise ValueError('expected one complete nonlinear trial')
    if 'Error: Numerical("P2 nonlinear iteration limit")' not in lines:
        raise ValueError('expected nonlinear iteration limit')
    ratios = [x['defect_n'] / x['tolerance_n'] for x in rows]
    if min(ratios) <= 1 or any(b['dense_solves'] < a['dense_solves'] for a, b in zip(rows, rows[1:])):
        raise ValueError('trace does not describe the expected failed trial')
    return {'trial_start_time_s': rows[0]['time_s'], 'linear_solves': len(rows),
            'first_defect_n': rows[0]['defect_n'], 'last_defect_n': rows[-1]['defect_n'],
            'minimum_defect_n': min(x['defect_n'] for x in rows),
            'last_tolerance_n': rows[-1]['tolerance_n'], 'last_defect_over_tolerance': ratios[-1],
            'minimum_defect_over_tolerance': min(ratios),
            'defect_increases': sum(b['defect_n'] > a['defect_n'] for a, b in zip(rows, rows[1:])),
            'maximum_advector_component_m_s': max(x['advector_max_m_s'] for x in rows),
            'dense_fallback_solves': rows[-1]['dense_solves'],
            'outcome': 'nonlinear iteration limit; no coupled step accepted',
            'scope': 'single synthetic pressure trial; not full-cycle or clinical validation',
            'checks_passed': True}


if __name__ == '__main__':
    source, output = map(Path, sys.argv[1:3])
    result = audit(source)
    with output.open('x', encoding='utf-8') as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write('\n')
    print(json.dumps(result, allow_nan=False))
