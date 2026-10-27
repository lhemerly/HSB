#!/usr/bin/env python3
"""Continuous linear vessel/channel reference using Euler-inverted Laplace transforms."""
import argparse,json,math,resource,shutil,time
from pathlib import Path
import numpy as np
import validate_synthetic_shunt as common
H=.0036;RHO=1060.;MU=.004;CL=3.5e-7;CR=7.5e-7;AREA=9e-6;K=100.;L1=.01;RP=1e6;R0=5e6;QS=1e-7;T=.12
SETTINGS={'normal':(18.4,64,48),'fine':(22.,128,64),'finer':(22.,192,96)};CASES=((12,123),(24,492),(24,984),(24,1968))
def laplace(s,n,modes,vessel=True,resistor=True):
    L=(n-1)*H/n;k=np.arange(1,2*modes,2,dtype='f8');lam=(MU/RHO)*(k*np.pi/H)**2;coeff=(2*H**2/(k*np.pi))*(4/(k*np.pi*RHO*L));ych=np.sum(coeff/(s+lam))
    diag=off=0j
    if vessel:
        z=(RHO/AREA)*s+8*np.pi*MU/AREA**2;y=(2*AREA/K)*s;gamma=np.sqrt(z*y);yc=np.sqrt(y/z);h=np.tanh(gamma*L1/2)
        plus=yc*h;minus=yc/h;plus/=1+RP*plus;minus/=1+RP*minus;diag=(plus+minus)/2;off=(plus-minus)/2
    g=1/R0 if resistor else 0.;branch=ych+g;a=CL*s+branch+diag;d=CR*s+branch+diag;b=off-branch
    pl0=-70*L;pr0=70*L;det=a*d-b*b;pl=(CL*pl0*d-b*CR*pr0)/det;pr=(a*CR*pr0-b*CL*pl0)/det
    q3=ych*(pl-pr);qin0=diag*pl+off*pr;qin1=off*pl+diag*pr;storage=(qin0+qin1)/s
    return np.array([pl,pr,q3,-qin0,-qin1,storage],dtype='complex128')
def invert(transform,t,settings):
    A,n,m=settings;partial=np.real(np.asarray(transform(A/(2*t)),dtype='complex128'))*.5;partials=[partial.copy()]
    for k in range(1,n+m+1):
        partial=partial+((-1.)**k)*np.real(np.asarray(transform((A+2j*np.pi*k)/(2*t)),dtype='complex128'));partials.append(partial.copy())
    weights=np.array([math.comb(m,j)/2.**m for j in range(m+1)]);return math.exp(A/2)/t*np.tensordot(weights,np.asarray(partials[n:n+m+1]),axes=(0,0))
def evaluate(n,steps,modes,settings,vessel=True,resistor=True):
    samples=[]
    for s in [math.floor(steps*k/4+.5) for k in (1,2,3,4)]:
        t=s*T/steps;mid=(s-.5)*T/steps;at=invert(lambda z:laplace(z,n,modes,vessel,resistor),t,settings);half=invert(lambda z:laplace(z,n,modes,vessel,resistor),mid,settings)
        samples.append({'step':s,'time_s':t,'midpoint_s':mid,'pressure_pa':[.3+float(at[0]),.3+float(at[1])],'pressure_difference_pa':float(at[0]-at[1]),
           'channel_flow_m3_s':float(half[2]),'vessel_outward_flow_m3_s':[float(at[3]),float(at[4])],'vessel_excess_volume_m3':float(at[5])})
    return samples
def difference(a,b,ps):
    return {'pressure':max(max(abs(x['pressure_pa'][i]-y['pressure_pa'][i]) for i in (0,1))/ps for x,y in zip(a,b)),
      'channel_flow':max(abs(x['channel_flow_m3_s']-y['channel_flow_m3_s'])/QS for x,y in zip(a,b)),
      'vessel_flow':max(max(abs(x['vessel_outward_flow_m3_s'][i]-y['vessel_outward_flow_m3_s'][i]) for i in (0,1))/QS for x,y in zip(a,b))}
def main(out):
    begin=time.monotonic();out.mkdir(parents=True,exist_ok=False);paths=[Path(x) for x in ('docs/pressure-channel-circulation-laplace-reference-plan.md','scripts/reference_pressure_channel_circulation_laplace.py','scripts/audit_pressure_channel_circulation_laplace.py','scripts/validate_synthetic_shunt.py')];hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    old=Path('data/direct-flow-validation/pressure-reservoir-holdout-reference-v1/results.json');prior=json.loads(old.read_text());tau=2*L1/math.sqrt(K/(2*RHO));times=sorted({s*T/steps for n,steps in CASES for s in [math.floor(steps*k/4+.5) for k in (1,2,3,4)]});function_errors={}
    for name,f,exact in [('constant',lambda s:1/s,lambda t:1.),('exponential',lambda s:1/(s+50),lambda t:math.exp(-50*t)),('sinusoidal',lambda s:136/(s*s+136**2),lambda t:math.sin(136*t)),('delayed_step',lambda s:np.exp(-tau*s)/s,lambda t:float(t>tau))]:
        function_errors[name]=max(abs(float(invert(f,t,SETTINGS['finer']))-exact(t)) for t in times)
    cases=[];issues=[]
    for n,steps in CASES:
        ps=140*(n-1)*H/n;runs={key:evaluate(n,steps,64,value) for key,value in SETTINGS.items()};mode32=evaluate(n,steps,32,SETTINGS['finer']);coarse=difference(runs['normal'],runs['fine'],ps);fine=difference(runs['fine'],runs['finer'],ps);mode=difference(mode32,runs['finer'],ps)
        L=(n-1)*H/n;initial=CL*(-70*L)+CR*(70*L);drift=max(abs(CL*(x['pressure_pa'][0]-.3)+CR*(x['pressure_pa'][1]-.3)+x['vessel_excess_volume_m3']-initial) for x in runs['finer'])
        isolated=evaluate(n,steps,64,SETTINGS['finer'],False,False);base=next(x for x in prior['cases'] if x['n']==n and x['steps']==steps);ip=max(max(abs(x['pressure_pa'][i]-y[k]) for i,k in enumerate(('left_pressure_pa','right_pressure_pa')))/ps for x,y in zip(isolated,base['modes_64_steps_32000']));iq=max(abs(x['channel_flow_m3_s']-y['midpoint_flow_m3_s'])/QS for x,y in zip(isolated,base['modes_64_steps_32000']))
        checks={'inverse_coarse':max(coarse.values())<=.002,'inverse_fine':max(fine.values())<=1e-5 and max(fine.values())<=max(coarse.values()),'modes':max(mode.values())<=.002,'storage':drift<=1e-12,'isolated_reference':max(ip,iq)<=1e-6}
        cases.append({'n':n,'steps':steps,'pressure_scale_pa':ps,'flow_scale_m3_s':QS,'inverse_coarse':coarse,'inverse_fine':fine,'mode_error':mode,'storage_drift_m3':drift,'isolated_error':{'pressure':ip,'channel_flow':iq},'checks':checks,'passed':all(checks.values()),'samples':runs['finer']})
        if not all(checks.values()):issues.append(f'{n}-{steps}')
        print(json.dumps({'n':n,'steps':steps,'checks':checks,'inverse_fine':fine,'isolated':[ip,iq]}),flush=True)
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;checks={'functions':all(v<=1e-5 for v in function_errors.values()),'cases':all(x['passed'] for x in cases),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-begin<=120 and rss<=2*1024**2}
    result={'schema':'pressure-channel-circulation-laplace-reference-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'function_errors':function_errors,'round_trip_delay_s':tau,'cases':cases,'source_sha256':hashes,'isolated_reference_sha256':common.sha(old),'wall_s':time.monotonic()-begin,'peak_rss_kib':rss,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'function_errors':function_errors,'issues':issues}),flush=True);return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
