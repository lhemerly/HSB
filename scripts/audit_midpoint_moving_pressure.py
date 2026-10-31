#!/usr/bin/env python3
"""Independently audit moving-mesh manufactured midpoint pressure."""
import hashlib
import json
import math
import sys
from pathlib import Path

NAMES=('quadratic','cubic','sinusoid')
LABELS=('4','8','16','32','unequal')


def scale(name,t):
    if name=='quadratic':return t*t
    if name=='cubic':return t*t*t
    if name=='sinusoid':return math.sin(3.7*t)
    raise ValueError('unknown time function')


def norm(values):return math.sqrt(math.fsum(v*v for v in values))


def audit(raw):
    data=json.loads(raw)
    if data['schema']!='heart-midpoint-moving-pressure-v1' or not data['completed']:raise ValueError('incomplete trace')
    vertices=[[x/2,y/2,z/2] for x in range(3) for y in range(3) for z in range(3)]
    if data['initial_vertices_m']!=vertices or [c['name'] for c in data['cases']]!=list(NAMES):raise ValueError('fixture identity')
    p2nodes={(x/4,y/4,z/4) for x in range(5) for y in range(5) for z in range(5)}
    max_coordinate=max_volume=max_velocity=max_stage=max_identity=max_two=max_three=0.0;reports=[]
    for case in data['cases']:
        if tuple(s['label'] for s in case['series'])!=LABELS:raise ValueError('level identities')
        summaries=[]
        for entry in case['series']:
            label=entry['label'];run=entry['run'];steps=run['steps'];durations=run['durations_s']
            expected=[0.1,0.2,0.3,0.4] if label=='unequal' else [1/int(label)]*int(label)
            if len(steps)!=len(expected) or len(durations)!=len(expected) or any(abs(a-b)>1e-15 for a,b in zip(durations,expected)):raise ValueError('durations')
            t=0.0;old=[0.0]*27;history=[]
            for row,h in zip(steps,durations):
                if abs(row['time_start_s']-t)>1e-14 or abs(row['dt_s']-h)>1e-15:raise ValueError('time')
                t+=h;mesh=row['mesh_vertices_m'];nodes=row['velocity_nodes_m'];velocity=row['velocity_m_s'];stage=row['stage_pressure_pa'];endpoint=row['endpoint_pressure_pa']
                if len(mesh)!=27 or len(nodes)!=125 or len(velocity)!=125 or len(stage)!=27 or len(endpoint)!=27 or any(len(x)!=3 for x in mesh+nodes+velocity):raise ValueError('shape')
                if not all(math.isfinite(x) for x in stage+endpoint+[v for a in mesh+nodes+velocity for v in a]) or not math.isfinite(row['volume_m3']) or not math.isfinite(row['relative_algebraic_residual']):raise ValueError('nonfinite')
                for (x,y,z),(X,Y,Z) in zip(mesh,vertices):max_coordinate=max(max_coordinate,abs(x-(X+0.2*t*Y)),abs(y-Y),abs(z-Z))
                # Undo the known affine shear to check every quadratic velocity node.
                recovered={(round(x-0.2*t*y,12),round(y,12),round(z,12)) for x,y,z in nodes}
                if recovered!=p2nodes:raise ValueError('P2 node geometry')
                max_volume=max(max_volume,abs(row['volume_m3']-1.0))
                max_velocity=max(max_velocity,max(abs(a-b) for p,u in zip(nodes,velocity) for a,b in zip(u,[0.2*p[1],0.0,0.0])))
                phi=[0.4*x-0.2*y+0.1*z for x,y,z in mesh];midpoint=t-h/2
                max_stage=max(max_stage,max(abs(p-scale(case['name'],midpoint)*q) for p,q in zip(stage,phi)))
                max_identity=max(max_identity,max(abs(e-2*s+o) for e,s,o in zip(endpoint,stage,old)))
                history.append((midpoint,stage))
                for count,key in [(2,'two_stage_pressure_pa'),(3,'three_stage_pressure_pa')]:
                    result=row[key]
                    if len(history)<count:
                        if result is not None:raise ValueError('premature estimate')
                        continue
                    if not isinstance(result,list) or len(result)!=27 or not all(math.isfinite(v) for v in result):raise ValueError('estimate shape')
                    selected=history[-count:];weights=[]
                    for j,(tj,_) in enumerate(selected):
                        w=1.0
                        for k,(tk,_) in enumerate(selected):
                            if k!=j:w*=(t-tk)/(tj-tk)
                        weights.append(w)
                    expected_value=[math.fsum(weights[j]*selected[j][1][k] for j in range(count)) for k in range(27)]
                    err=max(abs(a-b) for a,b in zip(result,expected_value))
                    if count==2:max_two=max(max_two,err)
                    else:max_three=max(max_three,err)
                old=endpoint
            if abs(t-1)>1e-14:raise ValueError('end time')
            exact=[scale(case['name'],1.0)*q for q in phi]
            summaries.append({'label':label,**{key+'_l2_pa':norm([a-b for a,b in zip(row[field],exact)]) for key,field in [('recursive','endpoint_pressure_pa'),('two_stage','two_stage_pressure_pa'),('three_stage','three_stage_pressure_pa')]}})
        reports.append({'name':case['name'],'series':summaries})
    checks={'coordinates':max_coordinate<1e-12,'volume':max_volume<1e-12,'velocity':max_velocity<1e-8,'stage_pressure':max_stage<1e-8,'endpoint_identity':max_identity<1e-12,'two_stage_formula':max_two<1e-12,'three_stage_formula':max_three<1e-12}
    return {'schema':'heart-midpoint-moving-pressure-audit-v1','trace_sha256':hashlib.sha256(raw).hexdigest(),'max_coordinate_error_m':max_coordinate,'max_volume_error_m3':max_volume,'max_velocity_component_error_m_s':max_velocity,'max_stage_pressure_error_pa':max_stage,'max_endpoint_identity_residual_pa':max_identity,'max_two_stage_formula_residual_pa':max_two,'max_three_stage_formula_residual_pa':max_three,'checks':checks,'all_checks_passed':all(checks.values()),'cases':reports}


def main():
    result=audit(Path(sys.argv[1]).read_bytes())
    with Path(sys.argv[2]).open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    if not result['all_checks_passed']:raise SystemExit(2)


if __name__=='__main__':main()
