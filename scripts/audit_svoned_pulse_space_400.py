#!/usr/bin/env python3
"""Declared 200-to-400 follow-up for the synthetic svOneD/Heart pulse."""
import json
import sys
from pathlib import Path
import audit_svoned_pulse
import audit_svoned_small_step_balance
from audit_svoned_pulse_space import load_field, max_native, max_heart

if len(sys.argv)!=9:
    raise SystemExit('usage: audit_svoned_pulse_space_400.py N200_12800 N200_25600 N400_12800 N400_25600 H200 H400 PRIOR_AUDIT NEW_REPORT')
p=list(map(Path,sys.argv[1:]));native={(n,s):p[2*i+j] for i,n in enumerate((200,400)) for j,s in enumerate((12800,25600))};heart={200:p[4],400:p[5]};prior=json.loads(p[6].read_text());checks={};pulse={};balance={};fields={}
for n in (200,400):
    for steps in (12800,25600):
        key=f'{n}-{steps}';d=native[n,steps];a=audit_svoned_pulse.audit(d,heart[n],n,steps);pulse[key]=a
        for k,v in a['checks'].items():checks[f'pulse-{key}-{k}']=v
        if not all(v for k,v in a['checks'].items() if k not in ('pressure_profile','flow_profile')):raise ValueError(f'invalid native control {key}')
        b=audit_svoned_small_step_balance.balance(d,heart[n],steps,n,require_profile=False);balance[key]=b
        for k,v in b['checks'].items():checks[f'balance-{key}-{k}']=v
        fields[n,steps]=(load_field(d,'pressure',n),load_field(d,'flow',n))
spatial={'native_200_400':max_native(fields[200,25600],fields[400,25600],200),
         'heart_200_400':max_heart(json.loads(heart[200].read_text())['samples'],json.loads(heart[400].read_text())['samples'],200)}
for solver in ('native','heart'):
    a=spatial[f'{solver}_200_400'];checks[f'{solver}-pressure']=a['pressure_max_pa']<.1;checks[f'{solver}-flow']=a['flow_max_m3_s']<1.25e-8
checks['heart-pressure-reduces']=spatial['heart_200_400']['pressure_max_pa']<prior['spatial']['heart_100_200']['pressure_max_pa']
temporal={}
for n in (200,400):
    p1,q1=fields[n,12800];p2,q2=fields[n,25600]
    val=max((abs(p1[i][j]-p2[i][j])*.1,i,j) for i in range(n+1) for j in range(21))
    temporal[str(n)]={'pressure_max_pa':val[0],'pressure_x_m':.1*val[1]/n,'pressure_time_s':.005*val[2]}
    checks[f'native-temporal-{n}']=val[0]<.1
r={'checks':checks,'pulse':pulse,'balance':balance,'spatial':spatial,'native_temporal':temporal,'previous_heart_100_200_pressure_max_pa':prior['spatial']['heart_100_200']['pressure_max_pa']}
with p[7].open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
print(json.dumps({'checks':checks,'spatial':spatial,'native_temporal':temporal},sort_keys=True))
if not all(checks.values()):raise SystemExit('400-cell follow-up failed; report retained')
