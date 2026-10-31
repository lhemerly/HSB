#!/usr/bin/env python3
"""Summarize diagnostic-only P2 Newton line-search failures."""
import ast
import json
import math
import re
import sys
from pathlib import Path

pattern = re.compile(
    r'^NEWTON_TRACE dt=(\S+) solve=(\d+) tol=(\S+) old=(\S+) '
    r'full=(\S+) trials=(\[.*\]) error=(.*)$'
)


def audit(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        if not line.startswith('NEWTON_TRACE '):
            continue
        m = pattern.fullmatch(line)
        if not m:
            raise ValueError('invalid trace line')
        dt, solve, tol, old, full, trials, error = m.groups()
        dt, tol, old, full = map(float, (dt, tol, old, full))
        trials = ast.literal_eval(trials)
        if not all(math.isfinite(x) and x > 0 for x in (dt, tol, old, full)):
            raise ValueError('invalid trace values')
        if error != 'numerical failure: P2 Newton line search':
            raise ValueError(f'unexpected traced failure: {error}')
        if len(trials) != 16 or any(not math.isfinite(v) or v < old for _, v in trials):
            raise ValueError('failed line search did not exhaust 16 non-descending trials')
        if any(trials[i][0] != trials[0][0] / 2**i for i in range(16)):
            raise ValueError('unexpected backtracking sequence')
        if not math.isclose(full, trials[0][1], rel_tol=1e-13, abs_tol=1e-25):
            raise ValueError('full step and first trial disagree')
        rows.append({'dt_s': dt, 'solve': int(solve), 'tolerance_n': tol,
                     'old_residual_n': old, 'full_step_residual_n': full,
                     'best_trial_residual_n': min(v for _, v in trials),
                     'smallest_alpha': trials[-1][0]})
    if not rows:
        raise ValueError('no line-search failures')
    return {'checks_passed': True, 'failed_line_searches': len(rows),
            'minimum_old_to_full_step_tolerance_ratio': min(r['old_residual_n']/r['tolerance_n'] for r in rows),
            'full_step_tolerance_not_current_iterate_tolerance': True,
            'rows': rows,
            'scope': 'Diagnostic fluid subsolves and pressure probes in a failed synthetic run; tolerances are evaluated at the full step, not independently at the current iterate.'}


if __name__ == '__main__':
    result = audit(sys.argv[1])
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('audited', result['failed_line_searches'], 'failed line searches')
