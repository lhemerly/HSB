#!/usr/bin/env python3
"""Independently verify manufactured midpoint pressure against analytic fields."""
import argparse
import hashlib
import json
import math
from pathlib import Path

NAMES=("quadratic","cubic","sinusoid")
LABELS=("2","4","8","16","32","unequal")


def scale(name,t):
    if name=="quadratic":return t*t
    if name=="cubic":return t*t*t
    if name=="sinusoid":return math.sin(2.3*t)
    raise ValueError("unknown time function")


def norm(values):return math.sqrt(math.fsum(x*x for x in values))


def audit(raw):
    data=json.loads(raw)
    if data['schema']!='heart-midpoint-pressure-manufactured-v1' or not data['completed']:raise ValueError('incomplete or incorrect trace')
    nodes=data['pressure_nodes_m']; nv=data['velocity_node_count']
    if len(nodes)!=27 or nv<=0 or nodes[0]!=[0.0,0.0,0.0] or any(len(p)!=3 or not all(math.isfinite(x) for x in p) for p in nodes):raise ValueError('invalid mesh')
    if tuple(c['name'] for c in data['cases'])!=NAMES:raise ValueError('wrong cases')
    # Independent validation of the entire regular unit-cube grid.
    if {tuple(p) for p in nodes}!={(x/2,y/2,z/2) for x in range(3) for y in range(3) for z in range(3)}:raise ValueError('mesh nodes')
    phi=[0.4*x-0.2*y+0.1*z for x,y,z in nodes]
    max_stage=max_velocity=max_identity=max_estimate=0.0;cases=[]
    for case in data['cases']:
        if tuple(s['label'] for s in case['series'])!=LABELS:raise ValueError('wrong levels')
        series=[]
        for entry in case['series']:
            run=entry['run'];label=entry['label'];steps=run['steps'];dt=run['durations_s']
            expected=[0.1,0.2,0.3,0.4] if label=='unequal' else [1/int(label)]*int(label)
            if len(dt)!=len(expected) or len(steps)!=len(expected) or any(abs(a-b)>1e-15 for a,b in zip(dt,expected)):raise ValueError('step sizes')
            t=0.0;old=[0.0]*len(nodes);prev=None;last_h=None
            for record,h in zip(steps,dt):
                if abs(record['time_start_s']-t)>1e-14 or abs(record['dt_s']-h)>1e-15:raise ValueError('time')
                stage=record['stage_pressure_pa'];end=record['endpoint_pressure_pa'];velocity=record['velocity_m_s'];estimate=record['two_stage_pressure_pa']
                if len(stage)!=len(nodes) or len(end)!=len(nodes) or len(velocity)!=nv or any(len(v)!=3 for v in velocity):raise ValueError('shape')
                values=stage+end+[x for v in velocity for x in v]
                if not all(math.isfinite(x) for x in values) or not math.isfinite(record['relative_algebraic_residual']):raise ValueError('nonfinite')
                exact_mid=[scale(case['name'],t+h/2)*p for p in phi]
                max_stage=max(max_stage,max(abs(a-b) for a,b in zip(stage,exact_mid)))
                max_velocity=max(max_velocity,max(abs(x) for v in velocity for x in v))
                max_identity=max(max_identity,max(abs(p-2*s+o) for p,s,o in zip(end,stage,old)))
                if prev is None:
                    if estimate is not None:raise ValueError('first-stage estimate')
                else:
                    if not isinstance(estimate,list) or len(estimate)!=len(nodes) or not all(math.isfinite(x) for x in estimate):raise ValueError('estimate shape')
                    # Algebraically equivalent weighted expression, independent of Rust implementation.
                    expected_estimate=[((last_h+2*h)*s-h*p)/(last_h+h) for p,s in zip(prev,stage)]
                    max_estimate=max(max_estimate,max(abs(a-b) for a,b in zip(estimate,expected_estimate)))
                prev=stage;last_h=h;old=end;t+=h
            if abs(t-1)>1e-14:raise ValueError('final time')
            exact=[scale(case['name'],1.0)*p for p in phi]
            rec_error=norm([a-b for a,b in zip(end,exact)]);est_error=norm([a-b for a,b in zip(estimate,exact)])
            series.append({'label':label,'recursive_l2_pa':rec_error,'two_stage_l2_pa':est_error})
        cases.append({'name':case['name'],'series':series})
    quadratic=cases[0]['series'][:5]; errors=[x['two_stage_l2_pa'] for x in quadratic]
    ratios=[b/a for a,b in zip(errors,errors[1:])]
    checks={'stage_pressure':max_stage<1e-8,'velocity':max_velocity<1e-8,'endpoint_reconstruction':max_identity<1e-12,'two_stage_formula':max_estimate<1e-12,'quadratic_refinement':all(r<0.3 for r in ratios),'quadratic_recursive_even_steps':all(x['recursive_l2_pa']<1e-8 for x in quadratic)}
    return {'schema':'heart-midpoint-pressure-manufactured-audit-v1','trace_sha256':hashlib.sha256(raw).hexdigest(),'max_stage_error_pa':max_stage,'max_velocity_m_s':max_velocity,'max_endpoint_identity_residual_pa':max_identity,'max_two_stage_formula_residual_pa':max_estimate,'quadratic_refinement_ratios':ratios,'checks':checks,'all_checks_passed':all(checks.values()),'cases':cases}


def main():
    p=argparse.ArgumentParser();p.add_argument('trace',type=Path);p.add_argument('output',type=Path);a=p.parse_args();report=audit(a.trace.read_bytes())
    with a.output.open('x') as f:json.dump(report,f,sort_keys=True,indent=2,allow_nan=False);f.write('\n')
    if not report['all_checks_passed']:raise SystemExit(2)


if __name__=='__main__':main()
