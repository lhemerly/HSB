#!/usr/bin/env python3
"""Audit the informed 800-cell synthetic pulse refinement without erasing prior failures."""
import hashlib
import json
import math
import sys
from pathlib import Path
import audit_svoned_pulse
import audit_svoned_small_step_balance
from audit_svoned_pulse_space import max_heart,max_native,load_field
from audit_svoned_pulse_heart_cfl import same_grid

if len(sys.argv)!=11:raise SystemExit('usage: audit_svoned_pulse_800.py REFERENCE INDEPENDENT N400_12800 N400_25600 N800_12800 N800_25600 H400_00625 H800_0125 H800_00625 NEW_REPORT')
p=list(map(Path,sys.argv[1:]));ref=json.loads(p[0].read_text());ind=json.loads(p[1].read_text());sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest();times=[.005*i for i in range(1,21)]
if ref.get('status')!='qualified' or not all(ref['checks'].values()) or ind.get('status')!='qualified' or not all(ind['checks'].values()) or ind.get('reference_sha256')!=sha(p[0]) or ref.get('cells')!=800 or ref.get('times_s')!=times:raise ValueError('reference qualification or binding mismatch')
cases=ind['cases'];expected={(i,t) for i in (0,200,400,600,799) for t in times}
if len(cases)!=100 or {(c['cell'],c['time_s']) for c in cases}!=expected:raise ValueError('independent audit coverage mismatch')
for c in cases:
    for k in ('pressure_error_pa','flow_error_m3_s'):
        if not math.isfinite(c[k]) or c[k]<0:raise ValueError('invalid independent error')
if max(c['pressure_error_pa'] for c in cases)!=ind['pressure_max_pa'] or max(c['flow_error_m3_s'] for c in cases)!=ind['flow_max_m3_s'] or ind['pressure_max_pa']>=.002 or ind['flow_max_m3_s']>=2e-11:raise ValueError('independent audit maxima mismatch')
space_e=json.loads(Path('docs/evidence/svoned-pulse-space-refinement.json').read_text())['local_artifacts_sha256'];cfl_e=json.loads(Path('docs/evidence/svoned-pulse-heart-cfl.json').read_text())['local_artifacts_sha256'];full=json.loads(Path('docs/evidence/svoned-pulse-linear-full-profile.json').read_text())
for j,steps in ((2,12800),(3,25600)):
    for name in ('oned.log','results_pulse_seg0_pressure.dat','results_pulse_seg0_flow.dat','results_pulse_seg0_area.dat'):
        if sha(p[j]/name)!=space_e[f'svoned-pulse-space-400-{steps}-v1/{name}']:raise ValueError('retained native 400 hash mismatch')
if sha(p[6])!=cfl_e['svoned-pulse-heart-cfl-400-0.0625-v1.json']:raise ValueError('retained Heart 400 hash mismatch')
h400,hcoarse,hfine=(json.loads(p[i].read_text()) for i in (6,7,8))
if h400.get('cfl_limit')!=.0625 or hcoarse.get('cfl_limit')!=.125 or hfine.get('cfl_limit')!=.0625 or any(x.get('spatial_scheme','maccormack')!='maccormack' for x in (h400,hcoarse,hfine)):raise ValueError('Heart configuration mismatch')
checks={};pulse={};balances={};fields={}
for n,steps,d,h in ((400,12800,p[2],p[6]),(400,25600,p[3],p[6]),(800,12800,p[4],p[8]),(800,25600,p[5],p[8])):
    key=f'{n}-{steps}';v=audit_svoned_pulse.audit(d,h,n,steps);pulse[key]=v
    for k,x in v['checks'].items():checks[f'pulse-{key}-{k}']=x
    if not all(x for k,x in v['checks'].items() if k not in ('pressure_profile','flow_profile')):raise ValueError('invalid pulse control '+key)
    b=audit_svoned_small_step_balance.balance(d,h,steps,n,require_profile=False);balances[key]=b
    for k,x in b['checks'].items():checks[f'balance-{key}-{k}']=x
    fields[n,steps]=(load_field(d,'pressure',n),load_field(d,'flow',n))
extra=audit_svoned_pulse.audit(p[5],p[7],800,25600)
for k,v in extra['checks'].items():checks[f'pulse-800-0.125-{k}']=v
spatial={'heart':max_heart(h400['samples'],hfine['samples'],400),'native':max_native(fields[400,25600],fields[800,25600],400)}
for solver in ('heart','native'):
    checks[f'spatial-{solver}-pressure']=spatial[solver]['pressure_max_pa']<.1;checks[f'spatial-{solver}-flow']=spatial[solver]['flow_max_m3_s']<1.25e-8
heart_time=same_grid(hcoarse['samples'],hfine['samples'],800);checks['heart-time-pressure']=heart_time['pressure_max_pa']<.025;checks['heart-time-flow']=heart_time['flow_max_m3_s']<1.25e-8
p1,q1=fields[800,12800];p2,q2=fields[800,25600];nt=max((abs(p1[i][j]-p2[i][j])*.1,i,j) for i in range(801) for j in range(21));native_time={'pressure_max_pa':nt[0],'x_m':.1*nt[1]/800,'time_s':.005*nt[2]};checks['native-time-pressure']=nt[0]<.1
rows=ref['rows']['deepest'];
if len(rows)!=20 or any(len(row)!=1600 or not all(math.isfinite(v) for v in row) for row in rows):raise ValueError('invalid full reference rows')
errors={k:[] for k in ('heart_pressure','heart_flow','native_pressure','native_flow')}
for j in range(20):
    for i,c in enumerate(hfine['samples'][j+1]['cells']):
        rp,rq=rows[j][i],rows[j][800+i];ep=.05*(p2[i][j+1]+p2[i+1][j+1]);eq=.5e-6*(q2[i][j+1]+q2[i+1][j+1])
        for k,v in [('heart_pressure',c['pressure_pa']-rp),('heart_flow',c['flow_m3_s']-rq),('native_pressure',ep-rp),('native_flow',eq-rq)]:errors[k].append((abs(v),i,j,v))
metrics={}
for k,v in errors.items():
    m=max(v);metrics[k]={'max_abs':m[0],'cell':m[1],'x_m':.1*(m[1]+.5)/800,'time_s':.005*(m[2]+1),'signed_error':m[3]};checks['reference-'+k]=m[0]<(.5 if 'pressure' in k else 2.5e-8)
prior=full['full_comparison']['checks'];prior_checks={k:v for k,v in prior.items() if k.startswith('original-sensitivity-')};new_status='passed' if all(checks.values()) else 'failed';overall='passed' if all(checks.values()) and all(prior_checks.values()) else 'failed'
r={'status':overall,'new_control_status':new_status,'checks':checks,'prior_sensitivity_checks':prior_checks,'pulse':pulse,'balance':balances,'spatial_400_800':spatial,'heart_cfl_sensitivity':heart_time,'native_time_sensitivity':native_time,'reference_accuracy_800':metrics,'prior_reference_accuracy_400':full['full_comparison']['metrics']['400'],'reference_sha256':sha(p[0]),'limitations':'Informed synthetic 800-cell control, linearized reference, sampled times; no clinical validation.'}
with p[9].open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
print(json.dumps({k:r[k] for k in ('status','new_control_status','checks','prior_sensitivity_checks','spatial_400_800','heart_cfl_sensitivity','native_time_sensitivity','reference_accuracy_800')},sort_keys=True))
if r['status']!='passed':raise SystemExit('overall study retains failed gates; report retained')
