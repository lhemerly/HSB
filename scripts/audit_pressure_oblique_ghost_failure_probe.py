#!/usr/bin/env python3
"""Independent sampled-failure location and f64 step reconstruction."""
import gzip,json,resource,shutil,time
import numpy as np
from audit_pressure_oblique_wall_velocity_f64 import ratios
from audit_pressure_corner_wall_velocity_f64 import component_step
from audit_sparse_pressure_vulkan import W,multi_ledger
from run_pressure_oblique_ghost_failure_probe import ROOT,TIMED,PRIOR,PRIOR_AUDIT,OUT as RUN,sha
DEST=ROOT/'data/direct-flow-validation/pressure-oblique-ghost-failure-probe-audit-v3'
def gz(path,columns):
 with gzip.open(path,'rb') as f:data=f.read()
 return np.frombuffer(data,dtype='<f8').reshape(-1,columns)
def main():
 DEST.mkdir();start=time.monotonic();shutil.copyfile(ROOT/'scripts/audit_pressure_oblique_ghost_failure_probe.py',DEST/'audit-script.py');run=json.loads((RUN/'run.json').read_text());prior=json.loads((PRIOR/'run.json').read_text());audit=json.loads(PRIOR_AUDIT.read_text());timed=json.loads((TIMED/'run.json').read_text());earlier=ROOT/'data/direct-flow-validation/pressure-oblique-ghost-failure-probe-audit-v1/audit.json';earlier_result=json.loads(earlier.read_text());assert len(run['cases'])==2 and audit['status']=='failed' and audit['audit_integrity']=='passed' and audit['run_sha256']==sha(PRIOR/'run.json')==run['prior_run_sha256'] and sha(PRIOR_AUDIT)==run['prior_audit_sha256'] and sha(TIMED/'run.json')==run['timed_run_sha256'] and earlier_result['status']=='passed' and earlier_result['run_sha256']==sha(RUN/'run.json')
 for f,h in run['source_sha256'].items():
  assert sha(RUN/'sources'/f)==h
  if f!='scripts/audit_pressure_oblique_ghost_failure_probe.py':assert sha(ROOT/f)==h
 results={};missing={}
 for factor in (2,4):
  name=f'{factor}x';row=run['cases'][name];p=RUN/name;source=TIMED/f'fractional-16-{factor}x-cpu';old=f'16-{factor}x-wall_velocity';assert prior['cases'][old]['exit_code']!=0 and 'invalid f64 populations' in (PRIOR/(old+'.stderr')).read_text()
  for f,h in row['outputs'].items():assert sha(p/f)==h
  assert sha(RUN/(name+'.stdout'))==row['stdout_sha256'] and sha(RUN/(name+'.stderr'))==row['stderr_sha256']
  if row['exit_code']!=0 or row['timeout'] or row['rss_exceeded']:
   missing[name]={'exit_code':row['exit_code'],'stderr':(RUN/(name+'.stderr')).read_text()[:1000]};continue
  assert row['free_before_bytes']>=24*1024**2 and row['peak_rss_kib']<=2*1024*1024 and row['wall_s']<=180
  for f,h in timed['runs'][source.name]['outputs'].items():assert sha(source/f)==h
  r=json.loads((source/'report.json').read_text());rec=json.loads((p/'report.json').read_text())
  if rec['status']!='sampled_invalid':missing[name]={'observed_status':rec['status']};continue
  assert r['n']==16 and r['steps']==363*factor and rec['checked_stride']==64 and 1<=rec['sampled_step']<=r['steps'] and ((rec['sampled_step']-1)%64==0 or rec['sampled_step']==r['steps'])
  idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');before=gz(p/'before.f64.gz',19);failed=gz(p/'failed.f64.gz',19);ledger=gz(p/'ledger.f64.gz',3);assert len(before)==len(failed)==len(idx) and len(ledger)==rec['sampled_step']
  applied,ids,dist=ratios(nodes,r,'wall_velocity');assert [x[0] for x in rec['wall_nodes']]==ids and np.allclose(rec['wall_velocity_ratios'],[d[2] for d in dist if d is not None],rtol=0,atol=1e-10)
  reference=component_step(before,src,nodes,idx,fractions,r,applied);finite=np.isfinite(reference)&np.isfinite(failed);assert np.array_equal(np.isfinite(reference),np.isfinite(failed));den=1e-12+1e-9*np.maximum(abs(reference[finite]),abs(failed[finite]));fraction=float(np.max(abs(reference[finite]-failed[finite])/den)) if finite.any() else 0.;assert fraction<=1.
  pop=failed+W;bad=~np.isfinite(failed)|(pop<=0);where=np.argwhere(bad);assert len(where)>0;compact,q=map(int,where[0]);ghosts={int(v) for v in nodes[:,0]};assert int(idx[compact])==rec['first_reported_dense_cell'] and q==rec['first_reported_direction'] and bool(int(idx[compact]) in ghosts)==rec['first_reported_is_pressure_ghost'] and int(np.count_nonzero(~np.isfinite(failed)))==rec['nonfinite_count'] and int(np.count_nonzero(np.isfinite(pop)&(pop<=0)))==rec['nonpositive_count']
  if np.isfinite(pop[compact,q]):assert abs(float(pop[compact,q])-rec['first_reported_population'])<=1e-12
  transfer,collision,_=multi_ledger(before,failed,src,nodes,idx,r);ledger_err=max(float(np.max(abs(transfer-ledger[-1,:2]))),abs(collision-ledger[-1,2]));ledger_scale=max(float(np.max(abs(ledger[-1]))),1e-30);assert ledger_err<=1e-11+1e-9*ledger_scale
  dense=int(idx[compact]);nx,ny,_=r['dimensions'];results[name]={'sampled_step':rec['sampled_step'],'sampled_time_s':rec['sampled_step']*r['timestep_s'],'first_reported_dense_cell':dense,'first_reported_xyz':[dense%nx,(dense//nx)%ny,dense//(nx*ny)],'first_reported_direction':q,'first_reported_is_pressure_ghost':rec['first_reported_is_pressure_ghost'],'first_reported_is_scaled_ghost':dense in ids,'first_reported_population':rec['first_reported_population'],'nonfinite_count':rec['nonfinite_count'],'nonpositive_count':rec['nonpositive_count'],'minimum_finite_population':rec['minimum_finite_population'],'sampled_mach':rec['sampled_mach'],'independent_step_tolerance_fraction':fraction,'ledger_error_kg':ledger_err,'reproduced':True}
 for key,value in results.items():
  assert all(value[f]==earlier_result['results'][key][f] for f in ('sampled_step','first_reported_dense_cell','first_reported_direction','nonfinite_count','nonpositive_count','minimum_finite_population'))
 out={'schema':'pressure-oblique-ghost-failure-probe-audit-v3','status':'passed' if not missing and len(results)==2 else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(DEST/'audit-script.py'),'earlier_audit_sha256':sha(earlier),'results':results,'missing_or_other_failures':missing,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (DEST/'audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':out['status'],'results':results,'other':missing}))
if __name__=='__main__':main()
