#!/usr/bin/env python3
"""Inspect charged retries in a failed synthetic run's provisional log."""
import json
import math
import re
import sys
from pathlib import Path

from audit_tetra_p2_progress import PATTERN as STEP

REJECT = re.compile(r'^retry rejected at (\S+) s, dt=(\S+) s, charged=(true|false), error=(.*)$')
WORK = re.compile(r'^retry work: measured FSI=(\d+), reserved FSI=(\d+), measured network steps=(\d+), reserved network steps=(\d+), measured sparse=(\d+), reserved sparse=(\d+)$')


def audit(path):
    lines = Path(path).read_text().splitlines()
    events = []
    previous = (0, 0, 0)
    for index, line in enumerate(lines):
        if not line.startswith('retry rejected '):
            continue
        m = REJECT.fullmatch(line)
        if not m or index + 1 >= len(lines):
            raise ValueError('malformed rejected attempt')
        time, dt, charged, error = m.groups()
        work = WORK.fullmatch(lines[index + 1])
        if not work:
            raise ValueError('missing work ledger')
        values = tuple(map(int, work.groups()))
        reservations = (values[1], values[3], values[5])
        if charged != 'true' or any(a <= b for a, b in zip(reservations, previous)):
            raise ValueError('retry was not charged or reservations did not increase')
        event = {'time_s': float(time), 'dt_s': float(dt), 'error': error,
                 'measured_fsi_evaluations': values[0], 'reserved_fsi_evaluations': values[1],
                 'measured_network_steps': values[2], 'reserved_network_steps': values[3],
                 'measured_sparse_work': values[4], 'reserved_sparse_work': values[5]}
        if not all(math.isfinite(event[k]) and event[k] > 0 for k in ('time_s', 'dt_s')):
            raise ValueError('invalid retry time')
        previous = reservations
        if 'FSI coupling did not converge' in error:
            following = next((STEP.fullmatch(x) for x in lines[index + 2:] if x.startswith('provisional step ')), None)
            if following is None:
                raise ValueError('no accepted provisional step after FSI failure')
            _, _, next_time, next_dt, *_ = following.groups()
            if not math.isclose(float(next_dt), event['dt_s'] / 2, rel_tol=0, abs_tol=5.1e-10):
                raise ValueError('FSI retry did not halve the timestep')
            if not math.isclose(float(next_time), event['time_s'] + float(next_dt), rel_tol=0, abs_tol=1.1e-9):
                raise ValueError('FSI retry did not advance from the rejected state')
            event['next_provisional_time_s'] = float(next_time)
            event['next_provisional_dt_s'] = float(next_dt)
        events.append(event)
    if not events or not any('FSI coupling did not converge' in e['error'] for e in events):
        raise ValueError('no FSI nonconvergence retry observed')
    return {'checks_passed': True, 'rejected_attempts': len(events), 'events': events,
            'terminal_log_line': lines[-1] if lines else '',
            'scope': 'Provisional log accounting only; reservations are conservative bounds and are not measured failed-attempt work.'}


if __name__ == '__main__':
    result = audit(sys.argv[1])
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('audited', result['rejected_attempts'], 'charged retry events')
