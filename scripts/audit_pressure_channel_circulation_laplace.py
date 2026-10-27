#!/usr/bin/env python3
"""Independent four-equation transform and Euler-summation reference audit."""
import hashlib,json,math,resource,time
from pathlib import Path
import numpy as np
import reference_pressure_channel_circulation_laplace as ref
ROOT=Path('data/direct-flow-validation/pressure-channel-circulation-laplace-reference-v1');FD=Path('data/direct-flow-validation/pressure-channel-circulation-linear-reference-fine-v1')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def response(s,n,modes):
    L=(n-1)*.0036/n;k=np.arange(1,2*modes,2,dtype='f8');lam=(.004/1060)*(k*np.pi/.0036)**2;ych=np.sum((2*.0036**2/(k*np.pi))*(4/(k*np.pi*1060*L))/(s+lam))
    z=1060/9e-6*s+8*np.pi*.004/(9e-6)**2;y=2*9e-6/100*s;gam=np.sqrt(z*y);yc=np.sqrt(y/z);a=yc/np.tanh(gam*.01);b=yc/np.sinh(gam*.01);g=1/5e6;rr=1/1e6;cl=3.5e-7;cr=7.5e-7
    A=np.array([[s*cl+g+ych+rr,-g-ych,-rr,0],[-g-ych,s*cr+g+ych+rr,0,-rr],[rr,0,-rr-a,b],[0,rr,b,-rr-a]],dtype='complex128')
    pl,pr,pa,pb=np.linalg.solve(A,np.array([cl*(-70*L),cr*(70*L),0,0],dtype='complex128'));ql=(pl-pa)*rr;qr=(pr-pb)*rr
    return np.array([pl,pr,ych*(pl-pr),-ql,-qr,(ql+qr)/s])
def euler(f,t,A,n,m):
    values=[np.real(f(A/(2*t)))/2]
    for k in range(1,n+m+1):values.append(values[-1]+(-1)**k*np.real(f((A+2j*np.pi*k)/(2*t))))
    work=np.array(values[n:n+m+1])
    for _ in range(m):work=(work[:-1]+work[1:])/2
    return np.exp(A/2)/t*work[0]
def main():
    begin=time.monotonic();r=json.loads((ROOT/'results.json').read_text());issues=[];errors={};checks={'sources':all(sha(ROOT/'sources'/p)==h and sha(p)==h for p,h in r['source_sha256'].items()),'original_reference_failed':not json.loads(Path('data/direct-flow-validation/pressure-channel-circulation-linear-reference-v1/results.json').read_text())['passed'],
      'fine_reference_failed':all(not json.loads((FD/f'n{n}'/'results.json').read_text())['passed'] for n in (12,24))}
    for c in r['cases']:
        n=c['n'];steps=c['steps'];ps=c['pressure_scale_pa'];maximum=0.;transform=0.
        for sample in c['samples']:
            t=sample['time_s'];mid=sample['midpoint_s'];now=euler(lambda s:response(s,n,64),t,22.,192,96);half=euler(lambda s:response(s,n,64),mid,22.,192,96)
            maximum=max(maximum,abs(now[0]+.3-sample['pressure_pa'][0])/ps,abs(now[1]+.3-sample['pressure_pa'][1])/ps,abs(half[2]-sample['channel_flow_m3_s'])/1e-7,abs(now[3]-sample['vessel_outward_flow_m3_s'][0])/1e-7,abs(now[4]-sample['vessel_outward_flow_m3_s'][1])/1e-7)
            for s in (22/(2*t),(22+2j*np.pi*20)/(2*t),(22+2j*np.pi*140)/(2*t)):
                a=response(s,n,64);b=ref.laplace(s,n,64);transform=max(transform,float(np.max(np.abs(a-b)/(1e-14+np.maximum(np.abs(a),np.abs(b))))))
        errors[f'{n}-{steps}']={'independent_inversion':float(maximum),'transform_relative':transform}
        if maximum>1e-6 or transform>1e-8:issues.append(f'{n}-{steps}')
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;checks.update({'no_issues':not issues,'reference_passed':r['passed'],'resource':time.monotonic()-begin<=120 and rss<=2*1024**2});result={'schema':'pressure-channel-circulation-laplace-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'errors':errors,'reference_sha256':sha(ROOT/'results.json'),'audit_sha256':sha(Path(__file__)),'wall_s':time.monotonic()-begin,'peak_rss_kib':rss,'clinical_acceptance':False}
    Path('docs/evidence/pressure-channel-circulation-laplace-reference-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
