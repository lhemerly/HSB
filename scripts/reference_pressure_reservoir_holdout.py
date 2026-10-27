#!/usr/bin/env python3
"""Freeze independently converged reversed-flow asymmetric-reservoir reference."""
import argparse,json,math,time
from pathlib import Path
import numpy as np
import validate_synthetic_shunt as common
H=.0036;RHO=1060.;NU=.004/RHO;CL=3.5e-7;CR=7.5e-7;T=.12
CASES=((12,123),(24,492),(24,984),(24,1968))
def evolve(n,steps,modes,limit):
 L=(n-1)*H/n;dt=T/steps;phase=[math.floor(steps*k/4+.5) for k in (1,2,3,4)]
 times=sorted(set([s*dt for s in phase]+[(s-.5)*dt for s in phase]));m=np.arange(1,2*modes,2,dtype='f8');lam=NU*(m*np.pi/H)**2;gain=4/(m*np.pi*RHO*L);coeff=2*H**2/(m*np.pi)
 p0=-140*L;left0=.3-70*L;right0=.3+70*L;y=np.zeros(modes+1);y[-1]=p0;now=0.;values={}
 def rhs(v):
  r=np.empty_like(v);r[:-1]=-lam*v[:-1]+gain*v[-1];r[-1]=-(1/CL+1/CR)*np.dot(coeff,v[:-1]);return r
 for target in times:
  count=math.ceil((target-now)/(T/limit));h=(target-now)/count
  for _ in range(count):
   k1=rhs(y);k2=rhs(y+.5*h*k1);k3=rhs(y+.5*h*k2);k4=rhs(y+h*k3);y+=h*(k1+2*k2+2*k3+k4)/6
  now=target;shift=y[-1]-p0;values[target]=(float(y[-1]),float(left0+shift*CR/(CL+CR)),float(right0-shift*CL/(CL+CR)),float(np.dot(coeff,y[:-1])))
 return [{'step':s,'time_s':s*dt,'midpoint_s':(s-.5)*dt,'pressure_difference_pa':values[s*dt][0],
   'left_pressure_pa':values[s*dt][1],'right_pressure_pa':values[s*dt][2],'midpoint_flow_m3_s':values[(s-.5)*dt][3]} for s in phase]
def main(out):
 start=time.monotonic();out.mkdir(parents=True,exist_ok=False);paths=[Path('docs/pressure-reservoir-holdout-plan.md'),Path('scripts/reference_pressure_reservoir_holdout.py'),Path('scripts/validate_synthetic_shunt.py')];hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);dst.write_bytes(p.read_bytes())
 cases=[];issues=[]
 for n,steps in CASES:
  coarse=evolve(n,steps,32,16000);mid=evolve(n,steps,64,16000);fine=evolve(n,steps,64,32000);p0=140*(n-1)*H/n;q0=max(abs(x['midpoint_flow_m3_s']) for x in fine);errors={}
  for name,a,b in [('mode',coarse,mid),('time',mid,fine)]:
   errors[name]={'pressure':max(abs(x[k]-y[k])/p0 for x,y in zip(a,b) for k in ('pressure_difference_pa','left_pressure_pa','right_pressure_pa')),
    'flow':max(abs(x['midpoint_flow_m3_s']-y['midpoint_flow_m3_s'])/q0 for x,y in zip(a,b))}
  passed=all(x['pressure']<=.001 and x['flow']<=.001 for x in errors.values()) and all(x['midpoint_flow_m3_s']<0 for x in fine)
  cases.append({'n':n,'steps':steps,'length_m':(n-1)*H/n,'pressure_scale_pa':p0,'flow_scale_m3_s':q0,'modes_32_steps_16000':coarse,'modes_64_steps_16000':mid,'modes_64_steps_32000':fine,'errors':errors,'passed':passed})
  if not passed:issues.append(f'{n}-{steps}')
  print(json.dumps({'n':n,'steps':steps,'passed':passed,'errors':errors}),flush=True)
 result={'schema':'pressure-reservoir-holdout-reference-v1','passed':not issues,'issues':issues,'cases':cases,'source_sha256':hashes,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
 (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
