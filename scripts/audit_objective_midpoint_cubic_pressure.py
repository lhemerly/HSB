#!/usr/bin/env python3
"""Independently audit a cubic-ramp objective midpoint FSI comparison."""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from audit_objective_midpoint_pressure_tail import audit_step

NAMES=['pressure-1e-8','pressure-1e-9','pressure-1e-11']
LIMITS=[1e-8,1e-9,1e-11]
STEPS=[4,8,16]
FIELDS=['velocity','pressure','two_stage_pressure','three_stage_pressure','displacement','solid_velocity']


def array(value):
    a=np.asarray(value,dtype=np.float64)
    if a.size==0 or not np.isfinite(a).all():raise ValueError('invalid field')
    return a


def audit(raw):
    data=json.loads(raw);result={'schema':'heart-objective-midpoint-cubic-audit-v1','trace_sha256':hashlib.sha256(raw).hexdigest()}
    if not data['completed']:
        if data.get('failed_case') not in NAMES or data.get('failed_steps') not in STEPS or not data.get('phase') or not data.get('error'):raise ValueError('malformed partial trace')
        result.update({'completed':False,'audit_integrity':'partial_failure_record','all_indicators_passed':False,'failed_case':data['failed_case'],'failed_steps':data['failed_steps'],'phase':data['phase'],'error':data['error']});return result
    if data['duration_s']!=0.01 or data['steps']!=STEPS or data['history']!='cubic' or [c['name'] for c in data['cases']]!=NAMES:raise ValueError('fixture identities')
    all_fields=[];max_identity=max_two=max_three=0.0
    for index,case in enumerate(data['cases']):
        if case['limit_pa']!=LIMITS[index] or [r['steps'] for r in case['series']]!=STEPS:raise ValueError('profile')
        fields={name:[] for name in FIELDS}
        for n,row in zip(STEPS,case['series']):
            if len(row['step_records'])!=n:raise ValueError('step count')
            for name in FIELDS:fields[name].append(array(row[name]))
            if fields['pressure'][-1].shape!=(64,) or any(fields[k][-1].shape!=(64,) for k in ['two_stage_pressure','three_stage_pressure']):raise ValueError('pressure shape')
            previous=np.zeros(64);stages=[]
            for i,step in enumerate(row['step_records']):
                dt=0.01/n;t=i*dt
                if not math.isclose(step['dt_s'],dt,rel_tol=1e-14) or not math.isclose(step['time_start_s'],t,abs_tol=1e-14):raise ValueError('time')
                for name,expected in [('old_port_pressure_pa',0.2*(t/0.01)**3),('new_port_pressure_pa',0.2*((t+dt)/0.01)**3)]:
                    values=array(step[name]);
                    if values.shape!=(36,) or not np.allclose(values,expected,rtol=1e-13,atol=1e-14):raise ValueError('pressure schedule')
                audit_step(step,LIMITS[index])
                endpoint=array(step['pressure']);stage=array(step['stage_pressure'])
                if endpoint.shape!=(64,) or stage.shape!=(64,):raise ValueError('stage shape')
                max_identity=max(max_identity,float(np.max(np.abs(2*stage-previous-endpoint))))
                stages.append(stage);previous=endpoint
            if not np.array_equal(previous,fields['pressure'][-1]):raise ValueError('final pressure')
            two=1.5*stages[-1]-0.5*stages[-2]
            three=(15.0/8.0)*stages[-1]-(5.0/4.0)*stages[-2]+(3.0/8.0)*stages[-3]
            max_two=max(max_two,float(np.max(np.abs(two-fields['two_stage_pressure'][-1]))))
            max_three=max(max_three,float(np.max(np.abs(three-fields['three_stage_pressure'][-1]))))
            expected_alts=2 if index==2 else 0
            if len(row['same_input'])!=expected_alts:raise ValueError('same input trials')
            for j,alt in enumerate(row['same_input']):
                if alt['name']!=NAMES[j] or alt['limit_pa']!=LIMITS[j] or alt['shared_input']!=row['step_records'][-1]['shared_input'] or alt['shared_input'] is None:raise ValueError('same input identity')
                audit_step(alt,LIMITS[j])
        all_fields.append(fields)
    if max(max_identity,max_two,max_three)>1e-12:raise ValueError('pressure reconstruction')
    refinement={};sensitivity={}
    for name,fields in zip(NAMES,all_fields):
        entries={}
        for field,values in fields.items():
            diffs=[float(np.linalg.norm(b-a)) for a,b in zip(values,values[1:])]
            if not all(math.isfinite(x) for x in diffs):raise ValueError('nonfinite differences')
            entries[field]={'adjacent_l2':diffs,'ratio':diffs[1]/diffs[0] if diffs[0] else None,'indicator_passed':bool(diffs[0]>0 and diffs[1]<=0.8*diffs[0])}
        refinement[name]=entries
    for i in range(2):
        entries={}
        for field in FIELDS:
            difference=float(np.linalg.norm(all_fields[i+1][field][-1]-all_fields[i][field][-1]));den=refinement[NAMES[i]][field]['adjacent_l2'][-1]
            entries[field]={'finest_l2':difference,'reference_temporal_l2':den,'indicator_passed':bool(den>0 and difference<=0.25*den)}
        sensitivity[NAMES[i]+' vs '+NAMES[i+1]]=entries
    passed=all(v['indicator_passed'] for entries in refinement.values() for v in entries.values()) and all(v['indicator_passed'] for entries in sensitivity.values() for v in entries.values())
    result.update({'completed':True,'audit_integrity':'passed','all_indicators_passed':bool(passed),'max_stage_identity_residual_pa':max_identity,'max_two_stage_residual_pa':max_two,'max_three_stage_residual_pa':max_three,'refinement':refinement,'sensitivity':sensitivity})
    return result


def main():
    if len(sys.argv)!=3:raise SystemExit('usage: audit_objective_midpoint_cubic_pressure.py TRACE OUTPUT')
    report=audit(Path(sys.argv[1]).read_bytes())
    with Path(sys.argv[2]).open('x') as f:json.dump(report,f,sort_keys=True,indent=2,allow_nan=False);f.write('\n')
    if not report['completed']:raise SystemExit(2)


if __name__=='__main__':main()
