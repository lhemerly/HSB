#!/usr/bin/env python3
"""Summarize the final failed Newton fluid trial in a synthetic FSI trace."""
import json
import math
import re
import sys
from pathlib import Path

ROW = re.compile(r'^NEWTON time=(\S+) solve=(\d+) defect=(\S+) tolerance=(\S+) adv_max=(\S+) state_max=(\S+) dense=(\d+)$')
PRESSURE = re.compile(r'^PRESSURE trial=(\d+) time=(\S+) pressure=\[(.*)\] error=Numerical\("P2 nonlinear iteration limit"\)$')


def audit(path):
    blocks = []
    failure = None
    for line in path.read_text(encoding='utf-8').splitlines():
        match = ROW.fullmatch(line)
        if match:
            t, solve, defect, tolerance, adv, state, dense = match.groups()
            row = {'time_s':float(t), 'solve':int(solve), 'defect_n':float(defect),
                   'tolerance_n':float(tolerance), 'advector_max_m_s':float(adv),
                   'state_max_m_s':float(state), 'dense_solves':int(dense)}
            if not all(math.isfinite(row[k]) for k in ('time_s','defect_n','tolerance_n','advector_max_m_s','state_max_m_s')) or row['tolerance_n'] <= 0:
                raise ValueError('invalid Newton trace')
            if row['solve'] == 1:
                blocks.append([])
            if not blocks or row['solve'] != len(blocks[-1]) + 1:
                raise ValueError('noncontiguous Newton iterations')
            blocks[-1].append(row)
        else:
            match = PRESSURE.fullmatch(line)
            if match:
                if failure is not None:
                    raise ValueError('multiple pressure failures')
                trial, time, pressure = match.groups()
                failure = {'trial':int(trial), 'time_s':float(time), 'pressure_pa':[float(x.strip()) for x in pressure.split(',')]}
    if not blocks or failure is None or not blocks[-1] or blocks[-1][-1]['time_s'] != failure['time_s']:
        raise ValueError('missing failed pressure trial')
    rows=blocks[-1]; ratios=[row['defect_n']/row['tolerance_n'] for row in rows]
    if min(ratios) <= 1 or any(b['dense_solves']<a['dense_solves'] for a,b in zip(rows,rows[1:])):
        raise ValueError('failed trial does not match its acceptance gate')
    return {'pressure_failure':failure, 'prior_newton_blocks':len(blocks)-1,
            'failed_linear_solves':len(rows), 'first_defect_n':rows[0]['defect_n'],
            'last_defect_n':rows[-1]['defect_n'], 'minimum_defect_n':min(x['defect_n'] for x in rows),
            'last_tolerance_n':rows[-1]['tolerance_n'], 'last_defect_over_tolerance':ratios[-1],
            'defect_increases':sum(b['defect_n']>a['defect_n'] for a,b in zip(rows,rows[1:])),
            'dense_fallback_solves':rows[-1]['dense_solves'],
            'outcome':'pressure trial failed; no coupled step accepted',
            'scope':'single synthetic FSI trace; not full-cycle or clinical validation', 'checks_passed':True}


if __name__ == '__main__':
    source, output = map(Path, sys.argv[1:3])
    result = audit(source)
    with output.open('x',encoding='utf-8') as stream:
        json.dump(result,stream,indent=2,allow_nan=False);stream.write('\n')
    print(json.dumps(result,allow_nan=False))
