#!/usr/bin/env python3
"""Check a diagnostic replay against the original provisional trajectory."""

import json
import math
import re
import sys
from pathlib import Path


DIAGNOSTIC = re.compile(
    r'NEWTON_DIAGNOSTIC solve=(\d+) picard=(true|false) old=(\S+) '
    r'next=(\S+) tolerance=(\S+) final_trial=(\S+) linear_residual=(\S+)'
)
EXTRA = re.compile(r'NEWTON_EXTRA solve=(\d+) picard=(true|false) exponent=(\d+) norm=(\S+)')


def frames(lines):
    prefix = 'provisional frame '
    return [json.loads(line[len(prefix):]) for line in lines if line.startswith(prefix)]


def audit(reference, replay):
    original = Path(reference).read_text().splitlines()
    observed = Path(replay).read_text().splitlines()
    a, b = frames(original), frames(observed)
    if not a or a != b:
        raise ValueError('replay does not reproduce the recorded provisional fields')
    if original[-1] != observed[-1]:
        raise ValueError('terminal error differs')
    rejected = []
    for line in observed:
        if not line.startswith('NEWTON_DIAGNOSTIC '):
            continue
        match = DIAGNOSTIC.fullmatch(line)
        if not match:
            raise ValueError('invalid diagnostic line')
        solve, picard, *values = match.groups()
        old, full, tolerance, final, linear = map(float, values)
        if not all(math.isfinite(x) and x >= 0 for x in (old, full, tolerance, final, linear)):
            raise ValueError('invalid diagnostic value')
        if final < old:
            raise ValueError('last trial would have satisfied the decrease test')
        rejected.append({'solve': int(solve), 'picard': picard == 'true',
                         'old_residual_n': old, 'full_candidate_residual_n': full,
                         'full_candidate_tolerance_n': tolerance,
                         'last_trial_residual_n': final, 'linear_relative_residual': linear})
    if not rejected:
        raise ValueError('no rejected directions')
    extra = {}
    for line in observed:
        if not line.startswith('NEWTON_EXTRA '):
            continue
        match = EXTRA.fullmatch(line)
        if not match:
            raise ValueError('invalid extra diagnostic line')
        solve, picard, exponent, norm = match.groups()
        key = (int(solve), picard == 'true')
        exponent, norm = int(exponent), float(norm)
        if not 16 <= exponent <= 25 or not math.isfinite(norm) or norm < 0:
            raise ValueError('invalid extra diagnostic value')
        extra.setdefault(key, []).append({'exponent': exponent, 'residual_n': norm})
    for item in rejected:
        key = (item['solve'], item['picard'])
        if key in extra:
            trials = extra.pop(key)
            if [t['exponent'] for t in trials] != list(range(16, 26)):
                raise ValueError('missing or duplicate extra trials')
            item['diagnostic_extra_trials'] = trials
            item['first_extra_descent_exponent'] = next(
                (t['exponent'] for t in trials if t['residual_n'] < item['old_residual_n']), None)
    if extra:
        raise ValueError('extra trials lack a matching rejected direction')
    return {'checks_passed': True, 'identical_provisional_frames': len(a),
            'terminal_error': observed[-1], 'rejected_directions': rejected,
            'last_trial_step_fraction': 2 ** -15,
            'scope': 'One instrumented synthetic replay. Linear relative residuals describe scaled systems and do not bound solution error for ill-conditioned matrices; the failed run has no committed trajectory.'}


if __name__ == '__main__':
    result = audit(sys.argv[1], sys.argv[2])
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('matched', result['identical_provisional_frames'], 'frames and audited',
          len(result['rejected_directions']), 'rejected directions')
