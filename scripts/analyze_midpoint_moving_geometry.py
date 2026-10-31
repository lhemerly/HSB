#!/usr/bin/env python3
"""Post-hoc exact-gradient oracle for the manufactured shearing mesh only."""
import hashlib
import json
import math
import sys
from pathlib import Path


def g(name,t):
    if name=='quadratic':return t*t
    if name=='cubic':return t*t*t
    if name=='sinusoid':return math.sin(3.7*t)
    raise ValueError('function')


def norm(x):return math.sqrt(math.fsum(v*v for v in x))


raw=Path(sys.argv[1]).read_bytes();data=json.loads(raw)
if not data['completed'] or data['schema']!='heart-midpoint-moving-pressure-v1':raise ValueError('incomplete')
report=[];maximum_offset_residual=0.0
for case in data['cases']:
    for series in case['series']:
        steps=series['run']['steps'];corrected=[];times=[];last_offset=None
        for row in steps:
            h=row['dt_s'];mid=row['time_start_s']+h/2;stage=row['stage_pressure_pa'];mesh=row['mesh_vertices_m'];
            if len(stage)!=27 or len(mesh)!=27:raise ValueError('shape')
            # For this affine shear and exact known pressure gradient only,
            # x_end - x_mid = 0.1*h*y and dp/dx = 0.4*g(mid).
            offset=[0.04*h*g(case['name'],mid)*p[1] for p in mesh]
            true_mid=[g(case['name'],mid)*(0.4*(p[0]-0.1*h*p[1])-0.2*p[1]+0.1*p[2]) for p in mesh]
            maximum_offset_residual=max(maximum_offset_residual,max(abs(s-o-t) for s,o,t in zip(stage,offset,true_mid)))
            corrected.append([s-o for s,o in zip(stage,offset)]);times.append(mid);last_offset=offset
        if maximum_offset_residual>1e-8:raise ValueError('unexpected stage field')
        target=1.0;selected=times[-3:];weights=[]
        for j,tj in enumerate(selected):
            w=1.0
            for k,tk in enumerate(selected):
                if k!=j:w*=(target-tk)/(tj-tk)
            weights.append(w)
        oracle=[math.fsum(weights[j]*corrected[-3+j][i] for j in range(3)) for i in range(27)]
        last=steps[-1];exact=[g(case['name'],target)*(0.4*x-0.2*y+0.1*z) for x,y,z in last['mesh_vertices_m']]
        report.append({'name':case['name'],'label':series['label'],'last_stage_coordinate_offset_l2_pa':norm(last_offset),'oracle_three_stage_endpoint_error_l2_pa':norm([a-b for a,b in zip(oracle,exact)])})
out={'schema':'heart-midpoint-moving-geometry-oracle-v1','trace_sha256':hashlib.sha256(raw).hexdigest(),'scope':'post-hoc manufactured analytic-gradient oracle; not a general numerical method','maximum_stage_offset_residual_pa':maximum_offset_residual,'cases':report}
with Path(sys.argv[2]).open('x') as f:json.dump(out,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
