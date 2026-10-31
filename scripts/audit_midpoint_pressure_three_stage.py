#!/usr/bin/env python3
"""Independently audit three-stage extrapolation against manufactured pressure."""
import argparse
import hashlib
import json
import math
from pathlib import Path

NAMES=("quadratic","cubic","quartic","sinusoid")
LABELS=("4","8","16","32","unequal")


def g(name,t):
    if name=='quadratic':return t*t
    if name=='cubic':return t*t*t
    if name=='quartic':return t*t*t*t
    if name=='sinusoid':return math.sin(4.7*t)
    raise ValueError('unknown pressure')


def norm(v):return math.sqrt(math.fsum(x*x for x in v))


def audit(raw):
    data=json.loads(raw)
    if data['schema']!='heart-midpoint-pressure-three-stage-v1' or not data['completed']:raise ValueError('incomplete trace')
    nodes=data['pressure_nodes_m'];nv=data['velocity_node_count'];cases=data['cases']
    if len(nodes)!=27 or nv<=0 or nodes[0]!=[0.0,0.0,0.0] or {tuple(p) for p in nodes}!={(x/2,y/2,z/2) for x in range(3) for y in range(3) for z in range(3)}:raise ValueError('mesh')
    if tuple((x['name'],x['perturbed']) for x in cases)!=tuple((name,noise) for name in NAMES for noise in (False,True)):raise ValueError('case identities')
    phi=[0.4*x-0.2*y+0.1*z for x,y,z in nodes]
    max_stage=max_velocity=max_identity=max_two=max_three=max_weight=0.0;reports=[]
    for case in cases:
        if tuple(x['label'] for x in case['series'])!=LABELS:raise ValueError('levels')
        summaries=[]
        for entry in case['series']:
            label=entry['label'];run=entry['run'];steps=run['steps'];durations=run['durations_s']
            expected=[0.1,0.2,0.3,0.4] if label=='unequal' else [1/int(label)]*int(label)
            if len(steps)!=len(expected) or len(durations)!=len(expected) or any(abs(a-b)>1e-15 for a,b in zip(durations,expected)):raise ValueError('durations')
            t=0.0;old=[0.0]*27;history=[]
            for i,(record,h) in enumerate(zip(steps,durations)):
                if abs(record['time_start_s']-t)>1e-14 or abs(record['dt_s']-h)>1e-15:raise ValueError('time')
                p=record['stage_pressure_pa'];endpoint=record['endpoint_pressure_pa'];vel=record['velocity_m_s'];two=record['two_stage_pressure_pa'];three=record['three_stage_pressure_pa']
                if len(p)!=27 or len(endpoint)!=27 or len(vel)!=nv or any(len(v)!=3 for v in vel):raise ValueError('shape')
                if not all(math.isfinite(x) for x in p+endpoint+[x for v in vel for x in v]) or not math.isfinite(record['relative_algebraic_residual']):raise ValueError('nonfinite')
                midpoint=t+h/2;offset=(1e-6 if i%2==0 else -1e-6) if case['perturbed'] else 0.0
                max_stage=max(max_stage,max(abs(a-(g(case['name'],midpoint)+offset)*q) for a,q in zip(p,phi)))
                max_velocity=max(max_velocity,max(abs(x) for v in vel for x in v))
                max_identity=max(max_identity,max(abs(e-2*s+o) for e,s,o in zip(endpoint,p,old)))
                history.append((midpoint,p));end=t+h
                for count,field in [(2,two),(3,three)]:
                    if len(history)<count:
                        if field is not None:raise ValueError('premature estimate')
                        continue
                    if not isinstance(field,list) or len(field)!=27 or not all(math.isfinite(x) for x in field):raise ValueError('estimate shape')
                    selected=history[-count:];weights=[]
                    for j,(tj,_) in enumerate(selected):
                        w=1.0
                        for k,(tk,_) in enumerate(selected):
                            if j!=k:w*=(end-tk)/(tj-tk)
                        weights.append(w)
                    if count==3:max_weight=max(max_weight,sum(abs(w) for w in weights))
                    predicted=[math.fsum(weights[j]*selected[j][1][k] for j in range(count)) for k in range(27)]
                    err=max(abs(a-b) for a,b in zip(field,predicted))
                    if count==2:max_two=max(max_two,err)
                    else:max_three=max(max_three,err)
                old=endpoint;t=end
            if abs(t-1)>1e-14:raise ValueError('end time')
            exact=[g(case['name'],1.0)*q for q in phi]
            summaries.append({'label':label,**{key+'_l2_pa':norm([a-b for a,b in zip(field,exact)]) for key,field in [('recursive',endpoint),('two_stage',two),('three_stage',three)]}})
        reports.append({'name':case['name'],'perturbed':case['perturbed'],'series':summaries})
    clean_quad=reports[0]['series'];clean_cubic=reports[2]['series'][:4];errors=[x['three_stage_l2_pa'] for x in clean_cubic];ratios=[b/a for a,b in zip(errors,errors[1:])]
    checks={'stage_pressure':max_stage<1e-8,'velocity':max_velocity<1e-8,'endpoint_identity':max_identity<1e-12,'two_stage_formula':max_two<1e-12,'three_stage_formula':max_three<1e-12,'weight_amplification':max_weight<=32,'clean_quadratic_exact':all(x['three_stage_l2_pa']<1e-8 for x in clean_quad),'clean_cubic_refinement':all(r<0.2 for r in ratios)}
    return {'schema':'heart-midpoint-pressure-three-stage-audit-v1','trace_sha256':hashlib.sha256(raw).hexdigest(),'max_stage_error_pa':max_stage,'max_velocity_component_m_s':max_velocity,'max_endpoint_identity_residual_pa':max_identity,'max_two_stage_formula_residual_pa':max_two,'max_three_stage_formula_residual_pa':max_three,'max_three_stage_weight_sum':max_weight,'clean_cubic_refinement_ratios':ratios,'checks':checks,'all_checks_passed':all(checks.values()),'cases':reports}


def main():
    p=argparse.ArgumentParser();p.add_argument('trace',type=Path);p.add_argument('output',type=Path);a=p.parse_args();report=audit(a.trace.read_bytes())
    with a.output.open('x') as f:json.dump(report,f,sort_keys=True,indent=2,allow_nan=False);f.write('\n')
    if not report['all_checks_passed']:raise SystemExit(2)


if __name__=='__main__':main()
