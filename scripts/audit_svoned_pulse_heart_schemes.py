#!/usr/bin/env python3
"""Audit informed opt-in Heart schemes against the synthetic external tube pulse."""
import json
import sys
from pathlib import Path
import audit_svoned_pulse
from audit_svoned_pulse_space import max_heart

if len(sys.argv)!=13:
    raise SystemExit('usage: audit_svoned_pulse_heart_schemes.py N100 N200 N400 MINMOD100 MINMOD200 MINMOD400 MC100 MC200 MC400 PRIOR_SPACE PRIOR400 NEW_REPORT')
p=list(map(Path,sys.argv[1:]));natives={n:p[i] for i,n in enumerate((100,200,400))};hearts={(scheme,n):p[3+3*i+j] for i,scheme in enumerate(('minmod','mc')) for j,n in enumerate((100,200,400))};old=json.loads(p[9].read_text());old400=json.loads(p[10].read_text());checks={};pulse={};spatial={}
for scheme in ('minmod','mc'):
    data={}
    for n in (100,200,400):
        key=f'{scheme}-{n}';a=audit_svoned_pulse.audit(natives[n],hearts[scheme,n],n,25600);pulse[key]=a
        for k,v in a['checks'].items():checks[f'{key}-{k}']=v
        if not all(v for k,v in a['checks'].items() if k not in ('pressure_profile','flow_profile')):raise ValueError(f'invalid input {key}')
        record=json.loads(hearts[scheme,n].read_text())
        if record.get('spatial_scheme') != scheme: raise ValueError(f'spatial scheme label mismatch {key}')
        data[n]=record['samples']
    for n in (100,200):
        key=f'{scheme}-{n}-{2*n}';pair=max_heart(data[n],data[2*n],n);spatial[key]=pair
        checks[f'{key}-pressure']=pair['pressure_max_pa']<.1
        checks[f'{key}-flow']=pair['flow_max_m3_s']<1.25e-8
    spatial[f'{scheme}-200-400']['pressure_less_than_coarse']=spatial[f'{scheme}-200-400']['pressure_max_pa']<spatial[f'{scheme}-100-200']['pressure_max_pa']
reference={'maccormack-100-200':old['spatial']['heart_100_200'],'maccormack-200-400':old400['spatial']['heart_200_400']}
r={'checks':checks,'pulse':pulse,'spatial':spatial,'maccormack_reference':reference}
with p[11].open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
print(json.dumps({'checks':checks,'spatial':spatial,'maccormack_reference':reference},sort_keys=True))
if not all(checks.values()):raise SystemExit('scheme comparison failed; report retained')
