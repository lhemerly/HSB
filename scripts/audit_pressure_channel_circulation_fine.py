#!/usr/bin/env python3
"""Audit finer RK4 reference against independent matrix exponential."""
import hashlib,json,time,resource
from pathlib import Path
import reference_pressure_channel_circulation_linear as matrix
ROOT=Path('data/direct-flow-validation/pressure-channel-circulation-linear-reference-fine-v1');OLD=Path('data/direct-flow-validation/pressure-channel-circulation-linear-reference-v1')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def diff(a,b,ps):
    return {'pressure':max(max(abs(x['pressure_pa'][i]-y['pressure_pa'][i]) for i in (0,1))/ps for x,y in zip(a,b)),
      'channel_flow':max(abs(x['channel_flow_m3_s']-y['channel_flow_m3_s'])/1e-7 for x,y in zip(a,b)),
      'vessel_flow':max(max(abs(x['vessel_outward_flow_m3_s'][i]-y['vessel_outward_flow_m3_s'][i]) for i in (0,1))/1e-7 for x,y in zip(a,b))}
def main():
    start=time.monotonic();old=json.loads((OLD/'results.json').read_text());checks={'prior_failure_preserved':not old['passed'] and all(not x['passed'] for x in old['cases'])};issues=[];errors={};runs={}
    for n,stepslist in ((12,[123]),(24,[492,984,1968])):
        out=ROOT/f'n{n}';r=json.loads((out/'results.json').read_text());runs[str(n)]={'passed':r['passed'],'sha256':sha(out/'results.json')}
        if not all(sha(out/'sources'/p)==h and sha(p)==h for p,h in r['source_sha256'].items()):issues.append('source '+str(n))
        oracle=matrix.solve(n,64,256,stepslist)
        if oracle['max_real_eigenvalue']>=1e-8 or oracle['max_eigen_residual']>=1e-10 or oracle['max_storage_drift_m3']>1e-12:issues.append('matrix '+str(n))
        for c in r['cases']:
            st=c['steps'];ps=c['pressure_scale_pa'];rks=r['runs'];get=lambda x:rks[x]['samples'][str(st)]
            coarse=diff(get('cells256'),get('cells512'),ps);fine=diff(get('cells512'),get('cells1024'),ps);mode=diff(get('modes32'),get('cells1024'),ps);temporal=diff(get('cells1024'),get('cells1024_fine_time'),ps);ind=diff(get('cells256'),oracle['samples'][str(st)],ps)
            errors[f'{n}-{st}']={'coarse':coarse,'fine':fine,'mode':mode,'time':temporal,'matrix_256':ind}
            computed={'spatial':max(fine.values())<=.002 and max(fine.values())<=max(coarse.values()),'modes':max(mode.values())<=.002,'time':max(temporal.values())<=1e-5,'storage':all(x['max_storage_drift_m3']<=1e-12 for x in rks.values())}
            if computed!=c['checks'] or c['passed']!=all(computed.values()) or max(ind.values())>1e-6:issues.append('case '+str(n)+'-'+str(st))
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;checks.update({'followup_passed':all(x['passed'] for x in runs.values()),'no_issues':not issues,'resource':time.monotonic()-start<=120 and rss<=2*1024**2});result={'schema':'pressure-channel-circulation-linear-reference-fine-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'errors':errors,'runs':runs,'prior_reference_sha256':sha(OLD/'results.json'),'audit_sha256':sha(Path(__file__)),'wall_s':time.monotonic()-start,'peak_rss_kib':rss,'clinical_acceptance':False}
    Path('docs/evidence/pressure-channel-circulation-linear-reference-fine-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
