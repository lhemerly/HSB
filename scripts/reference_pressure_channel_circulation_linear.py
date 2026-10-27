#!/usr/bin/env python3
"""Freeze a linear Stokes-channel / compliant-vessel reference by matrix modes."""
import argparse,json,math,os,resource,shutil,time
from pathlib import Path
import numpy as np
import validate_synthetic_shunt as common
H=.0036;RHO=1060.;MU=.004;CL=3.5e-7;CR=7.5e-7;AREA=9e-6;K=100.;L1=.01;RP=1e6;R0=5e6;QS=1e-7;T=.12
CASES=((12,123),(24,492),(24,984),(24,1968))
def matrix(n3,modes,cells):
    L=(n3-1)*H/n3;dx=L1/cells;cc=2*AREA/K;alph=AREA/RHO;drag=8*math.pi*MU/(RHO*AREA)
    k=np.arange(1,2*modes,2,dtype='f8');lam=(MU/RHO)*(k*math.pi/H)**2;gain=(2*H**2/(k*math.pi))*(4/(k*math.pi*RHO*L))/QS
    left=modes;right=modes+1;start=modes+2;qstart=start+cells;size=qstart+cells-1;A=np.zeros((size,size))
    for i in range(modes):A[i,i]=-lam[i];A[i,left]=gain[i];A[i,right]=-gain[i]
    A[left,:modes]=-QS/CL;A[right,:modes]=QS/CR
    # q_left=(pL-p[0]) / R, q_right=(p[-1]-pR) / R.
    A[left,left]-=(1/RP+1/R0)/CL;A[left,start]+=1/(RP*CL);A[left,right]+=1/(R0*CL)
    A[right,right]-=(1/RP+1/R0)/CR;A[right,start+cells-1]+=1/(RP*CR);A[right,left]+=1/(R0*CR)
    fac=QS/(cc*dx)
    A[start,left]+=1/(RP*QS)*fac;A[start,start]-=1/(RP*QS)*fac
    A[start+cells-1,start+cells-1]-=1/(RP*QS)*fac;A[start+cells-1,right]+=1/(RP*QS)*fac
    for j in range(1,cells):
        q=qstart+j-1;A[start+j-1,q]-=fac;A[start+j,q]+=fac
        A[q,start+j-1]=alph/(dx*QS);A[q,start+j]=-alph/(dx*QS);A[q,q]=-drag
    initial=np.zeros(size);initial[left]=-70*L;initial[right]=70*L
    return A,initial

def solve(n3,modes,cells,cases):
    A,y=matrix(n3,modes,cells);e,v=np.linalg.eig(A);co=np.linalg.solve(v,y);cond=float(np.linalg.cond(v));residual=float(np.linalg.norm(A@v-v*e)/max(np.linalg.norm(A)*np.linalg.norm(v),1e-300));
    times=sorted({s*T/steps for steps in cases for s in [math.floor(steps*k/4+.5) for k in (1,2,3,4)]}|{(s-.5)*T/steps for steps in cases for s in [math.floor(steps*k/4+.5) for k in (1,2,3,4)]})
    complex_states=v@(np.exp(e[:,None]*np.array(times)[None,:])*co[:,None]);imag=float(np.max(np.abs(complex_states.imag)));states=complex_states.real
    values={t:states[:,i] for i,t in enumerate(times)};left=modes;right=modes+1;start=modes+2;vol0=CL*y[left]+CR*y[right]+(2*AREA/K)*(L1/cells)*sum(y[start:start+cells]);drift=0.;out={}
    for st in states.T:drift=max(drift,abs(CL*st[left]+CR*st[right]+(2*AREA/K)*(L1/cells)*sum(st[start:start+cells])-vol0))
    for steps in cases:
        samples=[]
        for s in [math.floor(steps*k/4+.5) for k in (1,2,3,4)]:
            t=s*T/steps;mid=(s-.5)*T/steps;z=values[t];zm=values[mid]
            ql=(z[left]-z[start])/RP;qr=(z[start+cells-1]-z[right])/RP
            samples.append({'step':s,'time_s':t,'midpoint_s':mid,'pressure_pa':[.3+float(z[left]),.3+float(z[right])],
              'pressure_difference_pa':float(z[left]-z[right]),'channel_flow_m3_s':float(QS*sum(zm[:modes])),
              'vessel_outward_flow_m3_s':[-float(ql),float(qr)]})
        out[str(steps)]=samples
    return {'samples':out,'max_real_eigenvalue':float(max(e.real)),'max_eigenvector_condition':cond,'max_eigen_residual':residual,'max_imaginary_component':imag,'max_storage_drift_m3':drift}
def difference(a,b,ps):
    return {'pressure':max(max(abs(x['pressure_pa'][i]-y['pressure_pa'][i]) for i in (0,1))/ps for x,y in zip(a,b)),
      'channel_flow':max(abs(x['channel_flow_m3_s']-y['channel_flow_m3_s'])/QS for x,y in zip(a,b)),
      'vessel_flow':max(max(abs(x['vessel_outward_flow_m3_s'][i]-y['vessel_outward_flow_m3_s'][i]) for i in (0,1))/QS for x,y in zip(a,b))}
def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False);paths=[Path(x) for x in ('docs/pressure-channel-circulation-reference-plan.md','scripts/reference_pressure_channel_circulation_linear.py','scripts/audit_pressure_channel_circulation_linear_reference.py','scripts/validate_synthetic_shunt.py')];hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    cases=[];runs={};issues=[]
    for n3,stepslist in ((12,[123]),(24,[492,984,1968])):
        a=solve(n3,32,128,stepslist);b=solve(n3,64,64,stepslist);c=solve(n3,64,128,stepslist);runs[str(n3)]={'mode32_cells128':a,'mode64_cells64':b,'mode64_cells128':c}
        for steps in stepslist:
            ps=140*(n3-1)*H/n3;mode=difference(a['samples'][str(steps)],c['samples'][str(steps)],ps);space=difference(b['samples'][str(steps)],c['samples'][str(steps)],ps)
            checks={'mode':max(mode.values())<=.002,'vessel_space':max(space.values())<=.002,
              'stability':all(z['max_real_eigenvalue']<1e-8 and z['max_eigenvector_condition']<1e12 and z['max_eigen_residual']<1e-10 and z['max_imaginary_component']<1e-10 and z['max_storage_drift_m3']<=1e-12 for z in (a,b,c))}
            cases.append({'n':n3,'steps':steps,'pressure_scale_pa':ps,'flow_scale_m3_s':QS,'mode_error':mode,'vessel_space_error':space,'checks':checks,'passed':all(checks.values()),'samples':c['samples'][str(steps)]})
            if not all(checks.values()):issues.append(f'{n3}-{steps}')
            print(json.dumps({'n':n3,'steps':steps,'passed':all(checks.values()),'mode':mode,'space':space}),flush=True)
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;checks={'cases':len(cases)==4 and all(c['passed'] for c in cases),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=120 and rss<=2*1024**2}
    result={'schema':'pressure-channel-circulation-linear-reference-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'cases':cases,'model_runs':runs,'source_sha256':hashes,'wall_s':time.monotonic()-start,'peak_rss_kib':rss,'numpy_version':np.__version__,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'issues':issues,'wall_s':result['wall_s']}),flush=True);return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
