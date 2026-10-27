#!/usr/bin/env python3
"""Independent endpoint-system and wavefront-jump audit."""
import hashlib,json,math,resource,time
from pathlib import Path
import numpy as np
import audit_pressure_channel_circulation_laplace as independent
ROOT=Path('data/direct-flow-validation/pressure-channel-circulation-wavefront-reference-v1')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def separate_jumps(n):
    c=math.sqrt(100/(2*1060));tau=.01/c;impedance=1060*c/9e-6;reflection=(impedance-1e6)/(impedance+1e6);transfer=2*impedance/(impedance+1e6)**2;gamma=4*math.pi*.004/(1060*9e-6);L=(n-1)*.0036/n;left=-70*L;right=70*L
    first=np.array([0.,0.,0.,transfer*right*math.exp(-gamma*tau),transfer*left*math.exp(-gamma*tau),0.]);second=np.array([0.,0.,0.,-transfer*reflection*left*math.exp(-2*gamma*tau),-transfer*reflection*right*math.exp(-2*gamma*tau),0.]);return [(tau,first),(2*tau,second)]
def inverse(n,t):
    jumps=separate_jumps(n)
    def f(s):
        value=independent.response(s,n,64)
        for delay,jump in jumps:value-=jump*np.exp(-s*delay)/s
        return value
    result=independent.euler(f,t,22.,512,256)
    for delay,jump in jumps:
        if t>delay:result+=jump
    return result
def main():
    begin=time.monotonic();r=json.loads((ROOT/'results.json').read_text());issues=[];errors={};checks={'sources':all(sha(ROOT/'sources'/p)==h and sha(p)==h for p,h in r['source_sha256'].items()),
      'prior_laplace_failed':not json.loads(Path('data/direct-flow-validation/pressure-channel-circulation-laplace-reference-v1/results.json').read_text())['passed'],
      'prior_fine_failed':all(not json.loads(Path(f'data/direct-flow-validation/pressure-channel-circulation-linear-reference-fine-v1/n{n}/results.json').read_text())['passed'] for n in (12,24))}
    for n in (12,24):
        calculated=separate_jumps(n);saved=r['jumps'][str(n)]
        if any(abs(t-x['time_s'])>1e-15 or any(abs(v[3+i]-x['vessel_outward_flow_jump_m3_s'][i])>1e-20 for i in (0,1)) for (t,v),x in zip(calculated,saved)):issues.append('jumps '+str(n))
    for c in r['cases']:
        n=c['n'];steps=c['steps'];ps=c['pressure_scale_pa'];maximum=0.
        for sample in c['samples']:
            at=inverse(n,sample['time_s']);mid=inverse(n,sample['midpoint_s'])
            maximum=max(maximum,abs(at[0]+.3-sample['pressure_pa'][0])/ps,abs(at[1]+.3-sample['pressure_pa'][1])/ps,abs(mid[2]-sample['channel_flow_m3_s'])/1e-7,abs(at[3]-sample['vessel_outward_flow_m3_s'][0])/1e-7,abs(at[4]-sample['vessel_outward_flow_m3_s'][1])/1e-7)
        errors[f'{n}-{steps}']=float(maximum)
        if maximum>1e-6:issues.append('inverse '+str(n)+'-'+str(steps))
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;checks.update({'no_issues':not issues,'reference_passed':r['passed'],'resource':time.monotonic()-begin<=120 and rss<=2*1024**2});result={'schema':'pressure-channel-circulation-wavefront-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'errors':errors,'reference_sha256':sha(ROOT/'results.json'),'audit_sha256':sha(Path(__file__)),'wall_s':time.monotonic()-begin,'peak_rss_kib':rss,'clinical_acceptance':False}
    Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
