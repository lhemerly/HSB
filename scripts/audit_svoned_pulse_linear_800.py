#!/usr/bin/env python3
"""Separate scalar cell-edge audit for the informed 800-cell wave reference."""
import hashlib
import json
import math
import sys
from pathlib import Path
import audit_svoned_pulse_linear_cells as scalar

sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();TIMES=tuple(.005*i for i in range(1,21));INDICES=(0,200,400,600,799)

def main(reference,out):
    e=json.loads(Path('docs/evidence/svoned-pulse-linear-full-profile.json').read_text())
    if sha(Path(scalar.__file__))!=e['source_sha256']['scripts/audit_svoned_pulse_linear_cells.py']:raise ValueError('independent source digest mismatch')
    d=json.loads(reference.read_text())
    if d.get('status')!='qualified' or not all(d['checks'].values()) or d.get('cells')!=800 or d.get('times_s')!=list(TIMES) or d.get('settings',{}).get('deepest')!=[22.,4096,2048]:raise ValueError('reference qualification or metadata mismatch')
    rows=d['rows']['deepest']
    if len(rows)!=20 or any(len(row)!=1600 or not all(math.isfinite(v) for v in row) for row in rows):raise ValueError('invalid 800-cell reference profiles')
    errors=[]
    for i in INDICES:
        for j,t in enumerate(TIMES):
            p,q=scalar.invert(t,800,i);errors.append({'cell':i,'time_s':t,'pressure_error_pa':abs(p-rows[j][i]),'flow_error_m3_s':abs(q-rows[j][800+i])})
    p=max(c['pressure_error_pa'] for c in errors);q=max(c['flow_error_m3_s'] for c in errors);checks={'pressure':p<.002,'flow':q<2e-11,'count':len(errors)==100}
    r={'status':'qualified' if all(checks.values()) else 'failed','checks':checks,'reference_sha256':sha(reference),'pressure_max_pa':p,'flow_max_m3_s':q,'cases':errors,'limitations':'Same linearized model and inversion family; no clinical validation.'}
    with out.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:r[k] for k in ('status','checks','pressure_max_pa','flow_max_m3_s')},sort_keys=True))
    if r['status']!='qualified':raise SystemExit('800-cell independent reference audit failed')

if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('usage: audit_svoned_pulse_linear_800.py REFERENCE NEW_REPORT')
    main(Path(sys.argv[1]),Path(sys.argv[2]))
