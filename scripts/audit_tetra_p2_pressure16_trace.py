#!/usr/bin/env python3
"""Audit pressure-search events from one instrumented synthetic FSI step."""
import json,math,re,sys
from pathlib import Path
EVAL=re.compile(r'^EVAL trial=(\d+) time=(\S+) pressure=\[(.*)\]$')
FAILED=re.compile(r'^EVAL_FAILED trial=(\d+) error=Numerical\("P2 (?:nonlinear iteration limit|Newton line search)"\)$')
JAC=re.compile(r'^JACOBIAN_PROBE column=(\d+)$')
ACCEPT=re.compile(r'^ACCEPT_PRESSURE \[(.*)\] residual=(\S+)$')

def audit(path):
    events=[];accepted=[];kind='initial';failed=[]
    for line in path.read_text(encoding='utf-8').splitlines():
        m=JAC.fullmatch(line)
        if m:kind='jacobian-'+m.group(1);continue
        if line=='LINE_SEARCH_CANDIDATE':kind='line-search';continue
        m=EVAL.fullmatch(line)
        if m:
            trial,time,pressure=m.groups();row={'trial':int(trial),'time_s':float(time),'kind':kind,'pressure_pa':[float(x.strip()) for x in pressure.split(',')]}
            if not math.isfinite(row['time_s']) or any(not math.isfinite(x) for x in row['pressure_pa']):raise ValueError('invalid evaluation')
            events.append(row);kind='initial';continue
        m=FAILED.fullmatch(line)
        if m:
            trial=int(m.group(1))
            if not events or events[-1]['trial']!=trial:raise ValueError('failure/evaluation mismatch')
            failed.append(events[-1]);continue
        m=ACCEPT.fullmatch(line)
        if m:
            residual=float(m.group(2))
            if not math.isfinite(residual) or residual<0:raise ValueError('invalid accepted residual')
            accepted.append(residual)
    if not events or [e['trial'] for e in events]!=list(range(1,len(events)+1)) or not failed or not failed[-1]['kind'].startswith('jacobian-'):
        raise ValueError('unexpected pressure trace')
    if len({e['time_s'] for e in events})!=1 or any(b>=a for a,b in zip(accepted,accepted[1:])):raise ValueError('invalid pressure progress')
    return {'checks_passed':True,'time_s':events[0]['time_s'],'evaluations':len(events),'failed_evaluations':failed,
            'accepted_pressure_residuals_pa':accepted,'final_failure_kind':failed[-1]['kind'],
            'scope':'single synthetic failed coupled step; not a full-cycle or clinical validation'}

if __name__=='__main__':
    source,out=map(Path,sys.argv[1:3]);r=audit(source)
    with out.open('x') as f:json.dump(r,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(r,allow_nan=False))
