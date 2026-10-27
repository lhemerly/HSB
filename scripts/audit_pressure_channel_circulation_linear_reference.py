#!/usr/bin/env python3
"""Independent explicit-RK4 evaluation of the frozen linear reference equations."""
import hashlib,json,math,resource,time
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation/pressure-channel-circulation-linear-reference-v1');QS=1e-7;H=.0036;RHO=1060.;MU=.004;CL=3.5e-7;CR=7.5e-7;AREA=9e-6;K=100.;L1=.01;RP=1e6;R0=5e6;T=.12
CASES=((12,123),(24,492),(24,984),(24,1968))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rk4(n3,steps_list,max_dt):
    modes=64;cells=128;L=(n3-1)*H/n3;dx=L1/cells;line_c=2*AREA/K;k=np.arange(1,128,2,dtype='f8');lam=(MU/RHO)*(k*math.pi/H)**2
    forcing=(2*H**2/(k*math.pi))*(4/(k*math.pi*RHO*L))/QS;drag=8*math.pi*MU/(RHO*AREA);p0=modes+2;q0=p0+cells
    y=np.zeros(q0+cells-1);y[modes]=-70*L;y[modes+1]=70*L
    def rhs(v):
        pl,pr=v[modes:modes+2];p=v[p0:q0];q=v[q0:];left=(pl-p[0])/(RP*QS);right=(p[-1]-pr)/(RP*QS);direct=(pl-pr)/(R0*QS);channel=np.sum(v[:modes])
        r=np.empty_like(v);r[:modes]=-lam*v[:modes]+forcing*(pl-pr);r[modes]=QS*(-channel-left-direct)/CL;r[modes+1]=QS*(channel+right+direct)/CR
        r[p0]=QS*(left-q[0])/(line_c*dx);r[p0+1:q0-1]=QS*(q[:-1]-q[1:])/(line_c*dx);r[q0-1]=QS*(q[-1]-right)/(line_c*dx)
        r[q0:]=(AREA/RHO)*(p[:-1]-p[1:])/(dx*QS)-drag*q;return r
    target=sorted({s*T/st for st in steps_list for s in [math.floor(st*k/4+.5) for k in (1,2,3,4)]}|{(s-.5)*T/st for st in steps_list for s in [math.floor(st*k/4+.5) for k in (1,2,3,4)]});now=0.;values={}
    for end in target:
        count=math.ceil((end-now)/max_dt);dt=(end-now)/count
        for _ in range(count):
            a=rhs(y);b=rhs(y+dt*a/2);c=rhs(y+dt*b/2);d=rhs(y+dt*c);y+=dt*(a+2*b+2*c+d)/6
        now=end;values[end]=y.copy()
    out={}
    for steps in steps_list:
        samples=[]
        for s in [math.floor(steps*k/4+.5) for k in (1,2,3,4)]:
            z=values[s*T/steps];m=values[(s-.5)*T/steps];pl,pr=z[modes:modes+2];p=z[p0:q0];samples.append({'pressure_pa':[.3+pl,.3+pr],'channel_flow_m3_s':QS*sum(m[:modes]),'vessel_outward_flow_m3_s':[-(pl-p[0])/RP,(p[-1]-pr)/RP]})
        out[steps]=samples
    return out
def diff(a,b,scale):
    return max(max(max(abs(x['pressure_pa'][j]-y['pressure_pa'][j])/scale for j in (0,1)),abs(x['channel_flow_m3_s']-y['channel_flow_m3_s'])/QS,max(abs(x['vessel_outward_flow_m3_s'][j]-y['vessel_outward_flow_m3_s'][j])/QS for j in (0,1))) for x,y in zip(a,b))
def main():
    t=time.monotonic();ref=json.loads((ROOT/'results.json').read_text());checks={'source':all(sha(ROOT/'sources'/p)==h and sha(p)==h for p,h in ref['source_sha256'].items()),'reference_passed':ref['passed']};errors={};issues=[]
    for n3,stepslist in ((12,[123]),(24,[492,984,1968])):
        a=rk4(n3,stepslist,1e-5);b=rk4(n3,stepslist,5e-6)
        for steps in stepslist:
            old=next(x for x in ref['cases'] if x['n']==n3 and x['steps']==steps);ps=old['pressure_scale_pa'];errors[f'{n3}-{steps}']={'rk4_refinement':float(diff(a[steps],b[steps],ps)),'matrix_agreement':float(diff(b[steps],old['samples'],ps))}
            if max(errors[f'{n3}-{steps}'].values())>1e-6:issues.append(f'{n3}-{steps}')
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;checks.update({'no_issues':not issues,'resource':time.monotonic()-t<=120 and rss<=2*1024**2});result={'schema':'pressure-channel-circulation-linear-reference-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'errors':errors,'reference_sha256':sha(ROOT/'results.json'),'audit_sha256':sha(Path(__file__)),'wall_s':time.monotonic()-t,'peak_rss_kib':rss,'clinical_acceptance':False}
    Path('docs/evidence/pressure-channel-circulation-linear-reference-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
