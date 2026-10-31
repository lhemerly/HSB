#!/usr/bin/env python3
"""Finer-CFL follow-up to the synthetic Heart 1D pulse sensitivity audit."""
import json
import sys
from pathlib import Path
import audit_svoned_pulse
from audit_svoned_pulse_space import max_heart
from audit_svoned_pulse_heart_cfl import same_grid

if len(sys.argv)!=12:raise SystemExit('usage: audit_svoned_pulse_heart_cfl_fine.py N100 N200 N400 H100_0125 H200_0125 H400_0125 H100_00625 H200_00625 H400_00625 PRIOR NEW_REPORT')
p=list(map(Path,sys.argv[1:]));natives={n:p[i] for i,n in enumerate((100,200,400))};hearts={(n,c):p[3+3*i+j] for i,c in enumerate((.125,.0625)) for j,n in enumerate((100,200,400))};prior=json.loads(p[9].read_text());checks={};pulse={};data={};steps={};temporal={}
for n in (100,200,400):
    for c in (.125,.0625):
        key=f'{n}-{c}';record=json.loads(hearts[n,c].read_text())
        if record.get('spatial_scheme','maccormack')!='maccormack' or record.get('cfl_limit')!=c:raise ValueError(f'bad scheme/CFL label {key}')
        a=audit_svoned_pulse.audit(natives[n],hearts[n,c],n,25600);pulse[key]=a
        for k,v in a['checks'].items():checks[f'pulse-{key}-{k}']=v
        if not all(v for k,v in a['checks'].items() if k not in ('pressure_profile','flow_profile')):raise ValueError(f'invalid trajectory {key}')
        data[n,c]=record['samples'];steps[key]=record['accepted_steps']
    checks[f'steps-increase-{n}']=steps[f'{n}-0.0625']>steps[f'{n}-0.125']
    r=same_grid(data[n,.125],data[n,.0625],n);r['pressure_less_than_coarse_pair']=r['pressure_max_pa']<prior['temporal'][f'{n}-0.25-0.125']['pressure_max_pa'];temporal[str(n)]=r
    checks[f'time-{n}-pressure']=r['pressure_max_pa']<.025;checks[f'time-{n}-flow']=r['flow_max_m3_s']<1.25e-8
spatial={}
for n in (100,200):
    key=f'{n}-{2*n}';r=max_heart(data[n,.0625],data[2*n,.0625],n);r['pressure_less_than_cfl_0_125']=r['pressure_max_pa']<prior['spatial_cfl_0_125'][key]['pressure_max_pa'];spatial[key]=r
    checks[f'space-{key}-pressure']=r['pressure_max_pa']<.1;checks[f'space-{key}-flow']=r['flow_max_m3_s']<1.25e-8
result={'checks':checks,'pulse':pulse,'temporal':temporal,'spatial_cfl_0_0625':spatial,'accepted_steps':steps}
with p[10].open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
print(json.dumps({'checks':checks,'temporal':temporal,'spatial_cfl_0_0625':spatial,'accepted_steps':steps},sort_keys=True))
if not all(checks.values()):raise SystemExit('finer CFL/mesh sensitivity failed; report retained')
