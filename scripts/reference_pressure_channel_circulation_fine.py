#!/usr/bin/env python3
"""Finer RK4 convergence of the frozen linear multiscale reference."""
import argparse,json,math,resource,shutil,time
from pathlib import Path
import numpy as np
import validate_synthetic_shunt as common
H=.0036;RHO=1060.;MU=.004;CL=3.5e-7;CR=7.5e-7;AREA=9e-6;K=100.;L1=.01;RP=1e6;R0=5e6;QS=1e-7;T=.12

def solve(n3,steps_list,modes,cells,max_dt):
    start=time.monotonic();L=(n3-1)*H/n3;dx=L1/cells;line_c=2*AREA/K;k=np.arange(1,2*modes,2,dtype='f8');lam=(MU/RHO)*(k*math.pi/H)**2;forcing=(2*H**2/(k*math.pi))*(4/(k*math.pi*RHO*L))/QS;drag=8*math.pi*MU/(RHO*AREA);p0=modes+2;q0=p0+cells
    y=np.zeros(q0+cells-1);y[modes]=-70*L;y[modes+1]=70*L;initial=CL*y[modes]+CR*y[modes+1]+line_c*dx*sum(y[p0:q0])
    def rhs(v):
        pl,pr=v[modes:modes+2];p=v[p0:q0];q=v[q0:];left=(pl-p[0])/(RP*QS);right=(p[-1]-pr)/(RP*QS);direct=(pl-pr)/(R0*QS);channel=np.sum(v[:modes])
        r=np.empty_like(v);r[:modes]=-lam*v[:modes]+forcing*(pl-pr);r[modes]=QS*(-channel-left-direct)/CL;r[modes+1]=QS*(channel+right+direct)/CR
        r[p0]=QS*(left-q[0])/(line_c*dx);r[p0+1:q0-1]=QS*(q[:-1]-q[1:])/(line_c*dx);r[q0-1]=QS*(q[-1]-right)/(line_c*dx)
        r[q0:]=(AREA/RHO)*(p[:-1]-p[1:])/(dx*QS)-drag*q;return r
    times=sorted({s*T/st for st in steps_list for s in [math.floor(st*k/4+.5) for k in (1,2,3,4)]}|{(s-.5)*T/st for st in steps_list for s in [math.floor(st*k/4+.5) for k in (1,2,3,4)]});now=0.;values={};drift=0.;work=0
    for target in times:
        count=math.ceil((target-now)/max_dt);dt=(target-now)/count
        for _ in range(count):
            a=rhs(y);b=rhs(y+dt*a/2);c=rhs(y+dt*b/2);d=rhs(y+dt*c);y+=dt*(a+2*b+2*c+d)/6
        now=target;work+=count;values[target]=y.copy();drift=max(drift,abs(CL*y[modes]+CR*y[modes+1]+line_c*dx*sum(y[p0:q0])-initial))
        if not np.all(np.isfinite(y)):raise RuntimeError('reference unstable')
    out={}
    for steps in steps_list:
        samples=[]
        for s in [math.floor(steps*k/4+.5) for k in (1,2,3,4)]:
            t=s*T/steps;mid=(s-.5)*T/steps;z=values[t];m=values[mid];pl,pr=z[modes:modes+2];p=z[p0:q0]
            samples.append({'step':s,'time_s':t,'midpoint_s':mid,'pressure_pa':[.3+float(pl),.3+float(pr)],'pressure_difference_pa':float(pl-pr),
              'channel_flow_m3_s':float(QS*sum(m[:modes])),'vessel_outward_flow_m3_s':[-float((pl-p[0])/RP),float((p[-1]-pr)/RP)]})
        out[str(steps)]=samples
    return {'modes':modes,'cells':cells,'max_step_s':max_dt,'integration_steps':work,'max_storage_drift_m3':drift,'wall_s':time.monotonic()-start,'samples':out}
def difference(a,b,ps):
    return {'pressure':max(max(abs(x['pressure_pa'][i]-y['pressure_pa'][i]) for i in (0,1))/ps for x,y in zip(a,b)),
      'channel_flow':max(abs(x['channel_flow_m3_s']-y['channel_flow_m3_s'])/QS for x,y in zip(a,b)),
      'vessel_flow':max(max(abs(x['vessel_outward_flow_m3_s'][i]-y['vessel_outward_flow_m3_s'][i]) for i in (0,1))/QS for x,y in zip(a,b))}
def main(out,n):
    begin=time.monotonic();out.mkdir(parents=True,exist_ok=False);paths=[Path(x) for x in ('docs/pressure-channel-circulation-linear-reference-followup-plan.md','scripts/reference_pressure_channel_circulation_fine.py','scripts/audit_pressure_channel_circulation_fine.py','scripts/reference_pressure_channel_circulation_linear.py','scripts/validate_synthetic_shunt.py')];hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    steps=[123] if n==12 else [492,984,1968];configs=[('cells256',64,256,3e-6),('cells512',64,512,1.5e-6),('cells1024',64,1024,7.5e-7),('cells1024_fine_time',64,1024,3.75e-7),('modes32',32,1024,7.5e-7)];runs={}
    for name,m,c,dt in configs:
        runs[name]=solve(n,steps,m,c,dt);print(json.dumps({'run':name,'n':n,'wall_s':runs[name]['wall_s'],'steps':runs[name]['integration_steps']}),flush=True)
    ps=140*(n-1)*H/n;cases=[];issues=[]
    for st in steps:
        get=lambda key:runs[key]['samples'][str(st)]
        coarse=difference(get('cells256'),get('cells512'),ps);fine=difference(get('cells512'),get('cells1024'),ps);mode=difference(get('modes32'),get('cells1024'),ps);temporal=difference(get('cells1024'),get('cells1024_fine_time'),ps)
        checks={'spatial':max(fine.values())<=.002 and max(fine.values())<=max(coarse.values()),'modes':max(mode.values())<=.002,'time':max(temporal.values())<=1e-5,'storage':all(x['max_storage_drift_m3']<=1e-12 for x in runs.values())}
        cases.append({'n':n,'steps':st,'pressure_scale_pa':ps,'flow_scale_m3_s':QS,'coarse_error':coarse,'fine_error':fine,'mode_error':mode,'time_error':temporal,'checks':checks,'passed':all(checks.values()),'samples':get('cells1024_fine_time')})
        if not all(checks.values()):issues.append(f'{n}-{st}')
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;checks={'cases':all(x['passed'] for x in cases),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-begin<=120 and rss<=2*1024**2}
    result={'schema':'pressure-channel-circulation-linear-reference-fine-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'cases':cases,'runs':runs,'source_sha256':hashes,'wall_s':time.monotonic()-begin,'peak_rss_kib':rss,'numpy_version':np.__version__,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'issues':issues,'cases':[{k:v for k,v in c.items() if k not in ('samples',)} for c in cases],'wall_s':result['wall_s']}),flush=True);return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);p.add_argument('--n',required=True,type=int,choices=(12,24));a=p.parse_args();raise SystemExit(0 if main(a.output,a.n) else 2)
