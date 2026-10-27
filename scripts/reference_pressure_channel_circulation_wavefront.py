#!/usr/bin/env python3
"""Continuous linear reference with analytical wavefront-jump subtraction."""
import argparse,json,math,resource,shutil,time
from pathlib import Path
import numpy as np
import validate_synthetic_shunt as common
import reference_pressure_channel_circulation_laplace as base
H=.0036;RHO=1060.;MU=.004;CL=3.5e-7;CR=7.5e-7;AREA=9e-6;K=100.;L1=.01;RP=1e6;QS=1e-7;T=.12
SETTINGS={'normal':(18.4,128,64),'fine':(22.,256,128),'finer':(22.,512,256)};CASES=((12,123),(24,492),(24,984),(24,1968))
def jumps(n):
    c=math.sqrt(K/(2*RHO));tau=L1/c;drag=8*math.pi*MU/(RHO*AREA);g=AREA/(RHO*c);r=(1-RP*g)/(1+RP*g);amp=2*g/(1+RP*g)**2;length=(n-1)*H/n;pl=-70*length;pr=70*length
    first=np.array([0.,0.,0.,amp*pr*math.exp(-drag*tau/2),amp*pl*math.exp(-drag*tau/2),0.]);second=np.array([0.,0.,0.,-amp*r*pl*math.exp(-drag*tau),-amp*r*pr*math.exp(-drag*tau),0.])
    return [(tau,first),(2*tau,second)]
def inverse(n,modes,t,settings,vessel=True,resistor=True):
    js=jumps(n) if vessel else []
    def residual(s):
        y=base.laplace(s,n,modes,vessel,resistor).copy()
        for delay,jump in js:y-=jump*np.exp(-s*delay)/s
        return y
    value=base.invert(residual,t,settings)
    for delay,jump in js:
        if t>delay:value+=jump
    return value
def evaluate(n,steps,modes,settings,vessel=True,resistor=True):
    result=[]
    for s in [math.floor(steps*k/4+.5) for k in (1,2,3,4)]:
        t=s*T/steps;mid=(s-.5)*T/steps;z=inverse(n,modes,t,settings,vessel,resistor);m=inverse(n,modes,mid,settings,vessel,resistor)
        result.append({'step':s,'time_s':t,'midpoint_s':mid,'pressure_pa':[.3+float(z[0]),.3+float(z[1])],'pressure_difference_pa':float(z[0]-z[1]),
          'channel_flow_m3_s':float(m[2]),'vessel_outward_flow_m3_s':[float(z[3]),float(z[4])],'vessel_excess_volume_m3':float(z[5])})
    return result
def main(out):
    begin=time.monotonic();out.mkdir(parents=True,exist_ok=False);paths=[Path(x) for x in ('docs/pressure-channel-circulation-wavefront-reference-plan.md','scripts/reference_pressure_channel_circulation_wavefront.py','scripts/audit_pressure_channel_circulation_wavefront.py','scripts/reference_pressure_channel_circulation_laplace.py','scripts/audit_pressure_channel_circulation_laplace.py','scripts/validate_synthetic_shunt.py')];hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    old=Path('data/direct-flow-validation/pressure-reservoir-holdout-reference-v1/results.json');prior=json.loads(old.read_text());tau=L1/math.sqrt(K/(2*RHO));times=sorted({s*T/steps for n,steps in CASES for s in [math.floor(steps*k/4+.5) for k in (1,2,3,4)]});errors={}
    for name,f,exact in [('constant',lambda s:1/s,lambda t:1.),('exponential',lambda s:1/(s+50),lambda t:math.exp(-50*t)),('sinusoidal',lambda s:136/(s*s+136**2),lambda t:math.sin(136*t))]:
        errors[name]=max(abs(float(base.invert(f,t,SETTINGS['finer']))-exact(t)) for t in times)
    def delayed(t,rate):
        residual=lambda s:np.exp(-2*tau*s)/(s+rate)-np.exp(-2*tau*s)/s
        return float(base.invert(residual,t,SETTINGS['finer']))+float(t>2*tau)
    errors['delayed_step']=max(abs(delayed(t,0.)-float(t>2*tau)) for t in times)
    errors['delayed_decay']=max(abs(delayed(t,50.)-(math.exp(-50*(t-2*tau)) if t>2*tau else 0.)) for t in times)
    cases=[];issues=[]
    for n,steps in CASES:
        ps=140*(n-1)*H/n;runs={key:evaluate(n,steps,64,value) for key,value in SETTINGS.items()};mode32=evaluate(n,steps,32,SETTINGS['finer']);coarse=base.difference(runs['normal'],runs['fine'],ps);fine=base.difference(runs['fine'],runs['finer'],ps);mode=base.difference(mode32,runs['finer'],ps)
        length=(n-1)*H/n;initial=CL*(-70*length)+CR*(70*length);drift=max(abs(CL*(x['pressure_pa'][0]-.3)+CR*(x['pressure_pa'][1]-.3)+x['vessel_excess_volume_m3']-initial) for x in runs['finer'])
        isolated=evaluate(n,steps,64,SETTINGS['finer'],False,False);oldcase=next(x for x in prior['cases'] if x['n']==n and x['steps']==steps);ip=max(max(abs(x['pressure_pa'][i]-y[k]) for i,k in enumerate(('left_pressure_pa','right_pressure_pa')))/ps for x,y in zip(isolated,oldcase['modes_64_steps_32000']));iq=max(abs(x['channel_flow_m3_s']-y['midpoint_flow_m3_s'])/QS for x,y in zip(isolated,oldcase['modes_64_steps_32000']))
        checks={'inverse_coarse':max(coarse.values())<=.002,'inverse_fine':max(fine.values())<=1e-5 and max(fine.values())<=max(coarse.values()),'modes':max(mode.values())<=.002,'storage':drift<=1e-12,'isolated_reference':max(ip,iq)<=1e-6}
        cases.append({'n':n,'steps':steps,'pressure_scale_pa':ps,'flow_scale_m3_s':QS,'inverse_coarse':coarse,'inverse_fine':fine,'mode_error':mode,'storage_drift_m3':drift,'isolated_error':{'pressure':ip,'channel_flow':iq},'checks':checks,'passed':all(checks.values()),'samples':runs['finer']})
        if not all(checks.values()):issues.append(f'{n}-{steps}')
        print(json.dumps({'n':n,'steps':steps,'checks':checks,'inverse_fine':fine}),flush=True)
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;checks={'functions':all(v<=1e-5 for v in errors.values()),'cases':all(x['passed'] for x in cases),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-begin<=120 and rss<=2*1024**2}
    result={'schema':'pressure-channel-circulation-wavefront-reference-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'function_errors':errors,'one_way_delay_s':tau,'jumps':{str(n):[{'time_s':t,'vessel_outward_flow_jump_m3_s':[float(v[3]),float(v[4])]} for t,v in jumps(n)] for n in (12,24)},'cases':cases,'source_sha256':hashes,'isolated_reference_sha256':common.sha(old),'wall_s':time.monotonic()-begin,'peak_rss_kib':rss,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'function_errors':errors,'issues':issues}),flush=True);return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
