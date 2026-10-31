#!/usr/bin/env python3
"""Compare retained synthetic solver profiles with a qualified linear tube reference."""
import hashlib
import json
import math
import sys
from pathlib import Path
import audit_svoned_pulse

if len(sys.argv) not in (6,7):raise SystemExit('usage: compare_svoned_pulse_linear.py REFERENCE INDEPENDENT_AUDIT NATIVE_DIR HEART_JSON NEW_REPORT [finer|deep]')
setting=sys.argv[6] if len(sys.argv)==7 else 'finer'
if setting not in ('finer','deep'):raise ValueError('invalid reference setting')
ref_path,audit_path,native,heart_path,out=map(Path,sys.argv[1:6]);ref=json.loads(ref_path.read_text());ind=json.loads(audit_path.read_text());heart=json.loads(heart_path.read_text())
if ref.get('status')!='qualified' or not all(ref['checks'].values()) or ind.get('status')!='qualified' or not all(ind['checks'].values()) or ind.get('setting','finer')!=setting or ind.get('reference_sha256')!=hashlib.sha256(ref_path.read_bytes()).hexdigest():raise ValueError('reference or bound independent audit is not qualified')
if ref['x_m']!=[.025,.05,.075] or ref['times_s']!=[.005*i for i in range(1,21)] or heart.get('cfl_limit')!=.0625 or heart.get('spatial_scheme','maccormack')!='maccormack':raise ValueError('reference or Heart case metadata mismatch')
pre=audit_svoned_pulse.audit(native,heart_path,400,25600)
if not all(pre['checks'].values()):raise ValueError('native/Heart full-profile precheck failed')
def field(name):return [[float(v) for v in line.split()] for line in (native/f'results_pulse_seg0_{name}.dat').read_text().splitlines()]
p,q=field('pressure'),field('flow');rows=ref['reference_rows'][setting];result=[]
if len(rows)!=20 or any(len(row)!=6 or not all(math.isfinite(v) for v in row) for row in rows):raise ValueError('invalid reference rows')
for j,t in enumerate(ref['times_s'],1):
 for i,node in enumerate((100,200,300)):
    r=rows[j-1];cells=heart['samples'][j]['cells'];hp=.5*(cells[node-1]['pressure_pa']+cells[node]['pressure_pa']);hq=.5*(cells[node-1]['flow_m3_s']+cells[node]['flow_m3_s']);np=p[node][j]*.1;nq=q[node][j]*1e-6
    result.append({'time_s':t,'x_m':ref['x_m'][i],'reference_pressure_pa':r[i],'reference_flow_m3_s':r[i+3],
                   'heart_pressure_error_pa':hp-r[i],'heart_flow_error_m3_s':hq-r[i+3],
                   'native_pressure_error_pa':np-r[i],'native_flow_error_m3_s':nq-r[i+3]})
maxima={k:max(abs(v[k]) for v in result) for k in ('heart_pressure_error_pa','heart_flow_error_m3_s','native_pressure_error_pa','native_flow_error_m3_s')}
checks={k:value<(.5 if 'pressure' in k else 2.5e-8) for k,value in maxima.items()}
report={'status':'passed' if all(checks.values()) else 'failed','checks':checks,'maxima':maxima,'points':result,'reference_sha256':ind['reference_sha256'],'reference_setting':setting,'full_profile_precheck':pre['checks'],'limitations':'Linearized distributed-tube comparison on 60 sampled points; nonlinear, physical, anatomical and clinical validity remain unproven.'}
with out.open('x') as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
print(json.dumps({k:report[k] for k in ('status','checks','maxima')},sort_keys=True))
if report['status']!='passed':raise SystemExit('linear-reference comparison failed; report retained')
