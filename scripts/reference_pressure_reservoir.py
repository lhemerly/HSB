#!/usr/bin/env python3
"""Freeze converged incompressible modal reference for two reservoirs and a channel."""
import argparse
import json
import math
import time
from pathlib import Path

import numpy as np
import validate_synthetic_shunt as common

CASES=((8,91),(16,363),(32,1450),(16,726),(16,1452))
H=.004;RHO=1060.;NU=.004/RHO;C=5e-7;T=.2


def evolve(n,total,modes,steps):
    length=(n-1)*H/n;dt=T/total;phase=[math.floor(total*k/4+.5) for k in (1,2,3,4)]
    times=sorted(set([s*dt for s in phase]+[(s-.5)*dt for s in phase]));m=np.arange(1,2*modes,2,dtype='f8')
    lam=NU*(m*np.pi/H)**2;gain=4/(m*np.pi*RHO*length);coeff=2*H*H/(m*np.pi)
    y=np.zeros(modes+1);y[-1]=100*length;now=0.;result={}
    def rhs(x):
        z=np.empty_like(x);z[:-1]=-lam*x[:-1]+gain*x[-1];z[-1]=-2*np.dot(coeff,x[:-1])/C;return z
    for target in times:
        count=math.ceil((target-now)/(T/steps));h=(target-now)/count
        for _ in range(count):
            k1=rhs(y);k2=rhs(y+.5*h*k1);k3=rhs(y+.5*h*k2);k4=rhs(y+h*k3);y+=h*(k1+2*k2+2*k3+k4)/6
        now=target;result[target]=(float(y[-1]),float(np.dot(coeff,y[:-1])))
    return [{'step':s,'time_s':s*dt,'midpoint_s':(s-.5)*dt,'pressure_difference_pa':result[s*dt][0],
        'midpoint_flow_m3_s':result[(s-.5)*dt][1]} for s in phase]


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False);paths=[Path('docs/pressure-reservoir-coupling-plan.md'),Path('scripts/reference_pressure_reservoir.py'),Path('scripts/validate_synthetic_shunt.py')]
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);dst.write_bytes(p.read_bytes())
    cases=[];issues=[]
    for n,total in CASES:
        coarse=evolve(n,total,32,16000);medium=evolve(n,total,64,16000);fine=evolve(n,total,64,32000)
        p0=100*(n-1)*H/n;qnorm=max(abs(row['midpoint_flow_m3_s']) for row in fine)
        errors={}
        for label,a,b in [('mode',coarse,medium),('time',medium,fine)]:
            errors[label]={'pressure':max(abs(x['pressure_difference_pa']-y['pressure_difference_pa'])/p0 for x,y in zip(a,b)),
              'flow':max(abs(x['midpoint_flow_m3_s']-y['midpoint_flow_m3_s'])/qnorm for x,y in zip(a,b))}
        passed=all(v['pressure']<=.001 and v['flow']<=.001 for v in errors.values()) and all(math.isfinite(x['pressure_difference_pa']) and math.isfinite(x['midpoint_flow_m3_s']) for x in fine)
        cases.append({'n':n,'steps':total,'length_m':(n-1)*H/n,'initial_pressure_difference_pa':p0,'reference_flow_scale_m3_s':qnorm,
            'modes_32_steps_16000':coarse,'modes_64_steps_16000':medium,'modes_64_steps_32000':fine,'errors':errors,'passed':passed})
        print(json.dumps({'n':n,'steps':total,'passed':passed,'errors':errors}),flush=True)
        if not passed:issues.append(f'reference {n}-{total}')
    result={'schema':'pressure-reservoir-reference-v1','passed':not issues,'issues':issues,'cases':cases,'source_sha256':hashes,
        'wall_s':time.monotonic()-start,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');return result['passed']


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
