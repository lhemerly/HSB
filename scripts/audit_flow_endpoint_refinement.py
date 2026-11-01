#!/usr/bin/env python3
"""Independent exact RCR pressure and FLOW check for three synthetic grids."""
import csv
import hashlib
import json
import math
import sys
from pathlib import Path
if len(sys.argv)!=7:
    raise SystemExit('usage: python3 audit_flow_endpoint_refinement.py AUDIT200 AUDIT400 AUDIT800 FIT200 FIT400 FIT800')
audits=list(map(Path,sys.argv[1:4])); fits=list(map(Path,sys.argv[4:7]))
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path): return json.loads(path.read_bytes())
records=[read(p) for p in audits]
if [r['status'] for r in records]!=['acceptance_failed','passed','passed'] or records[0]['pressure_holdout_gate']!='failed':
    raise ValueError('expected retained coarse failure and two passing finer checks')
case_ref=read(fits[0]/'candidate-012'/'case.json')
if case_ref['simulation_parameters']['rho_infty']!=0:
    raise ValueError('endpoint setting missing')
results=[]
for n,fit,audit,receipt in zip([200,400,800],fits,audits,records):
    model=read(fit/'candidate-012'/'case.json')
    norm=json.loads(json.dumps(model));norm['simulation_parameters']['number_of_time_pts_per_cardiac_cycle']=201
    if norm!=case_ref or model['simulation_parameters']['number_of_time_pts_per_cardiac_cycle']!=n+1:
        raise ValueError('case differs beyond time resolution')
    if receipt['fit_receipt_sha256']!=sha(fit/'fit.json'):
        raise ValueError('fit identity mismatch')
    run=read(fit/'candidate-012'/'execution.json'); path=fit/'candidate-012'/'output.csv'
    if run['result']['csv_sha256']!=sha(path) or run['expected_samples']!=10*n+1:
        raise ValueError('solver output identity mismatch')
    fields={'flow:INFLOW:branch0_seg0':[], 'pressure:INFLOW:branch0_seg0':[], 'pressure:branch0_seg0:OUT':[]}
    with path.open(newline='') as f:
        for row in csv.DictReader(f):
            if row['name'] in fields: fields[row['name']].append((float(row['time']),float(row['y'])))
    if any(len(v)!=10*n+1 for v in fields.values()): raise ValueError('field sample count')
    bc=model['boundary_conditions'][1]['bc_values']; wave=model['boundary_conditions'][0]['bc_values']
    if bc!={'C':0.0001,'Pd':0.0,'Rd':1000.0,'Rp':1000.0} or wave['t']!=[0,0.25,0.5,0.75,1] or wave['Q']!=[10,30,10,-5,10]:
        raise ValueError('unexpected synthetic RCR inputs')
    r=model['vessels'][0]['zero_d_element_values']['R_poiseuille']; dt=1/n; pc=1000*sum(wave['Q'])/len(wave['Q']); tau=0.1
    def q(i):
        pos=(i%n)/n; k=min(int(pos*4),3);a=pos*4-k
        return (1-a)*wave['Q'][k]+a*wave['Q'][k+1]
    max_p=0.;max_q=0.;initial_error=None
    for i in range(10*n+1):
        t=i/n; flow=q(i)
        for arr in fields.values():
            if abs(arr[i][0]-t)>1e-10: raise ValueError('time grid mismatch')
        flow_error=abs(fields['flow:INFLOW:branch0_seg0'][i][1]-flow)
        if i==0:initial_error=fields['flow:INFLOW:branch0_seg0'][0][1]-flow
        else:max_q=max(max_q,flow_error)
        if i>=9*n:
            p_in=pc+(1000+r)*flow;p_out=pc+1000*flow
            max_p=max(max_p,abs(fields['pressure:INFLOW:branch0_seg0'][i][1]-p_in),abs(fields['pressure:branch0_seg0:OUT'][i][1]-p_out))
        if i<10*n:
            q_next=q(i+1);slope=(q_next-flow)/dt
            pc=1000*(q_next-slope*tau)+(pc-1000*(flow-slope*tau))*math.exp(-dt/tau)
    if max_q>=1e-5: raise ValueError('positive-time flow gate failed')
    results.append({'intervals_per_cycle':n,'maximum_last_cycle_pressure_error':max_p,'maximum_positive_time_flow_error':max_q,'initial_flow_error':initial_error,'fit_receipt_sha256':sha(fit/'fit.json'),'solver_output_sha256':sha(path),'fit_audit_sha256':sha(audit),'fit_audit_status':receipt['status'],'holdout_standardized_rmse':receipt['holdout_standardized_rmse']})
if not (results[2]['maximum_last_cycle_pressure_error']<results[1]['maximum_last_cycle_pressure_error']<results[0]['maximum_last_cycle_pressure_error']):
    raise ValueError('declared pressure refinement gate failed')
print(json.dumps({'status':'passed','scope':'informed synthetic final-cycle RCR refinement; original coarse holdout failure remains; not clinical validation','runs':results},indent=2))
