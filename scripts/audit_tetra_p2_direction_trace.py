#!/usr/bin/env python3
"""Audit diagnostic-only Newton direction samples from the synthetic FSI run."""
import ast
import json
import math
import re
import sys
from pathlib import Path

PATTERN = re.compile(
    r'^DIRECTION time=(\S+) dt=(\S+) picard=(true|false) solve=(\d+) '
    r'old=(\S+) oldtol=(\S+) full=(\S+) fulltol=(\S+) dv=(\S+) dp=(\S+) '
    r'linear=(\S+) samples=(\[.*\])$'
)


def audit(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        if not line.startswith('DIRECTION '):
            continue
        match = PATTERN.fullmatch(line)
        if not match:
            raise ValueError('malformed diagnostic line')
        time, dt, picard, solve, old, oldtol, full, fulltol, dv, dp, linear, samples = match.groups()
        time, dt, old, oldtol, full, fulltol, dv, dp, linear = map(
            float, (time, dt, old, oldtol, full, fulltol, dv, dp, linear)
        )
        values = (time, dt, old, oldtol, full, fulltol, dv, dp, linear)
        if not all(math.isfinite(v) and v >= 0 for v in values) or not dt or not old or not oldtol:
            raise ValueError('invalid diagnostic value')
        samples = ast.literal_eval(samples)
        if len(samples) != 3 or any(len(sample) != 3 for sample in samples):
            raise ValueError('unexpected sample count')
        for (alpha, residual, derivative_error), expected in zip(samples, (2**-16, 2**-20, 2**-24)):
            if alpha != expected or not all(math.isfinite(v) and v >= 0 for v in (residual, derivative_error)):
                raise ValueError('invalid directional sample')
        rows.append({'time_s': time, 'dt_s': dt, 'picard': picard == 'true', 'solve': int(solve),
                     'old_residual_n': old, 'old_tolerance_n': oldtol, 'full_residual_n': full,
                     'full_tolerance_n': fulltol, 'maximum_velocity_step_m_s': dv,
                     'maximum_pressure_step_pa': dp, 'linear_relative_residual': linear,
                     'samples': [{'alpha': a, 'residual_n': r, 'directional_error_n': e} for a, r, e in samples]})
    if not rows:
        raise ValueError('no directional failures')
    newton = [r for r in rows if not r['picard']]
    return {'checks_passed': True, 'failed_searches': len(rows), 'newton_failures': len(newton),
            'picard_failures': len(rows) - len(newton),
            'minimum_old_residual_to_own_tolerance': min(r['old_residual_n']/r['old_tolerance_n'] for r in rows),
            'maximum_velocity_step_m_s': max(r['maximum_velocity_step_m_s'] for r in rows),
            'maximum_pressure_step_pa': max(r['maximum_pressure_step_pa'] for r in rows),
            'newton_sample_2_24_error_to_old_residual_min_max': [min(r['samples'][-1]['directional_error_n']/r['old_residual_n'] for r in newton), max(r['samples'][-1]['directional_error_n']/r['old_residual_n'] for r in newton)] if newton else None,
            'rows': rows,
            'scope': 'Finite-difference diagnostic probes in a failed synthetic coupled run. The sample errors include quadratic terms and floating-point cancellation; they are not a conditioning proof.'}


if __name__ == '__main__':
    result = audit(sys.argv[1])
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('audited', result['failed_searches'], 'failed directions')
