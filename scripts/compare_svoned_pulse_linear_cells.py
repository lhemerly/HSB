#!/usr/bin/env python3
"""Full synthetic pulse cell-average comparison against a bound linear reference."""
import hashlib
import json
import math
import sys
from pathlib import Path
import audit_svoned_pulse
from audit_svoned_pulse_space import max_heart

if len(sys.argv)!=11:raise SystemExit('usage: compare_svoned_pulse_linear_cells.py REFERENCE INDEPENDENT N100 N200 N400 H100 H200 H400 PRIOR_CFL_AUDIT NEW_REPORT')
p=list(map(Path,sys.argv[1:]));ref_path,ind_path=p[:2];native={n:p[2+i] for i,n in enumerate((100,200,400))};heart={n:p[5+i] for i,n in enumerate((100,200,400))};prior_path=p[8];out=p[9]
sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest()
ref=json.loads(ref_path.read_text());ind=json.loads(ind_path.read_text());evidence=json.loads(Path('docs/evidence/svoned-pulse-heart-cfl.json').read_text());hashes=evidence['local_artifacts_sha256']
if ref.get('status')!='qualified' or not all(ref['checks'].values()) or ind.get('status')!='qualified' or not all(ind['checks'].values()) or ind.get('reference_sha256')!=sha(ref_path):raise ValueError('full reference or bound independent audit is not qualified')
if ref.get('sizes')!=[100,200,400] or ref.get('times_s')!=[.005*i for i in range(1,21)] or len(ind.get('cases',[]))!=300:raise ValueError('reference metadata mismatch')
cases=ind['cases']
expected={(n,i,.005*j) for n in (100,200,400) for i in (0,n//4,n//2,3*n//4,n-1) for j in range(1,21)}
actual={(c['cells'],c['cell'],c['time_s']) for c in cases}
if len(cases)!=300 or actual!=expected:raise ValueError('independent audit case coverage mismatch')
for c in cases:
    for key in ('pressure_error_pa','flow_error_m3_s'):
        if not math.isfinite(c[key]) or c[key]<0:raise ValueError('invalid independent audit error')
if max(c['pressure_error_pa'] for c in cases)!=ind['pressure_max_pa'] or max(c['flow_error_m3_s'] for c in cases)!=ind['flow_max_m3_s'] or ind['pressure_max_pa']>=.002 or ind['flow_max_m3_s']>=2e-11:raise ValueError('independent audit maxima mismatch')
if sha(prior_path)!=hashes['svoned-pulse-heart-cfl-fine-audit-v1.json']:raise ValueError('prior sensitivity audit digest mismatch')
prior=json.loads(prior_path.read_text());rows=ref['rows']['deepest'];total=700
if len(rows)!=20 or any(len(row)!=2*total or not all(math.isfinite(v) for v in row) for row in rows):raise ValueError('invalid reference cells')
pulse={};data={};metrics={};checks={};offset=0
for n in (100,200,400):
    h=heart[n];d=native[n];heart_key=f'svoned-pulse-heart-cfl-{n}-0.0625-v1.json'
    dir_key=f'svoned-pulse-space-{n}-25600-v1' if n in (100,400) else 'svoned-small-step-25600-tight10-v1'
    if sha(h)!=hashes[heart_key]:raise ValueError(f'Heart trajectory digest mismatch {n}')
    for name in ('oned.log','results_pulse_seg0_pressure.dat','results_pulse_seg0_flow.dat','results_pulse_seg0_area.dat'):
        if sha(d/name)!=hashes[f'{dir_key}/{name}']:raise ValueError(f'native artifact digest mismatch {n} {name}')
    record=json.loads(h.read_text())
    if record.get('cfl_limit')!=.0625 or record.get('spatial_scheme','maccormack')!='maccormack':raise ValueError('incorrect Heart configuration')
    data[n]=record['samples'];a=audit_svoned_pulse.audit(d,h,n,25600);pulse[str(n)]=a
    for k,v in a['checks'].items():checks[f'precheck-{n}-{k}']=v
    if not all(a['checks'].values()):raise ValueError(f'preexisting solver precheck failed {n}')
    def field(name):return [[float(x) for x in line.split()] for line in (d/f'results_pulse_seg0_{name}.dat').read_text().splitlines()]
    pmat,qmat=field('pressure'),field('flow');errors={k:[] for k in ('heart_pressure','heart_flow','native_pressure','native_flow')}
    for j in range(20):
        for i,c in enumerate(data[n][j+1]['cells']):
            rp,rq=rows[j][offset+i],rows[j][total+offset+i];ep=.05*(pmat[i][j+1]+pmat[i+1][j+1]);eq=.5e-6*(qmat[i][j+1]+qmat[i+1][j+1]);
            for k,val in [('heart_pressure',c['pressure_pa']-rp),('heart_flow',c['flow_m3_s']-rq),('native_pressure',ep-rp),('native_flow',eq-rq)]:errors[k].append((abs(val),i,j,val))
    metrics[str(n)]={}
    for k,values in errors.items():
        maximum=max(values);metrics[str(n)][k]={'max_abs':maximum[0],'cell':maximum[1],'x_m':.1*(maximum[1]+.5)/n,'time_s':.005*(maximum[2]+1),'signed_error':maximum[3]}
        checks[f'accuracy-{n}-{k}']=maximum[0]<(.5 if 'pressure' in k else 2.5e-8)
    offset+=n
spatial={}
for n in (100,200):
    key=f'{n}-{2*n}';r=max_heart(data[n],data[2*n],n);old=prior['spatial_cfl_0_0625'][key]
    for k in ('pressure_max_pa','flow_max_m3_s','pressure_time_s','pressure_x_m','flow_time_s','flow_x_m'):
        if r[k]!=old[k]:raise ValueError(f'prior sensitivity mismatch {key} {k}')
    spatial[key]=r;checks[f'original-sensitivity-{key}-pressure']=r['pressure_max_pa']<.1;checks[f'original-sensitivity-{key}-flow']=r['flow_max_m3_s']<1.25e-8
trends={k:all(metrics[str(a)][k]['max_abs']>metrics[str(b)][k]['max_abs'] for a,b in ((100,200),(200,400))) for k in ('heart_pressure','heart_flow','native_pressure','native_flow')}
accuracy={k:v for k,v in checks.items() if k.startswith('accuracy-')}
report={'status':'passed' if all(checks.values()) else 'failed','reference_accuracy_status':'passed' if all(accuracy.values()) else 'failed','checks':checks,'metrics':metrics,'spatial_sensitivity':spatial,'accuracy_decreases_on_both_refinements':trends,'reference_sha256':sha(ref_path),'independent_audit_sha256':sha(ind_path),'limitations':'Linearized cell-average reference; sampled times only, no nonlinear, patient or clinical validation.'}
with out.open('x') as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
print(json.dumps({k:report[k] for k in ('status','reference_accuracy_status','checks','metrics','spatial_sensitivity','accuracy_decreases_on_both_refinements')},sort_keys=True))
if report['status']!='passed':raise SystemExit('full comparison has failed gates; report retained')
