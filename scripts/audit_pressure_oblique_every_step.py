#!/usr/bin/env python3
"""Independent first-invalid step and saved-failure replay comparison."""
import gzip,json,resource,shutil,time
import numpy as np
from audit_pressure_oblique_wall_velocity_f64 import ratios
from audit_pressure_corner_wall_velocity_f64 import component_step
from audit_sparse_pressure_vulkan import C,W
from run_pressure_oblique_every_step import ROOT,TIMED,PRIOR,PRIOR_AUDIT,OUT as RUN,sha
DEST=ROOT/'data/direct-flow-validation/pressure-oblique-every-step-audit-v2'
def gz(path,columns):
 with gzip.open(path,'rb') as f:data=f.read()
 return np.frombuffer(data,dtype='<f8').reshape(-1,columns)
def main():
 DEST.mkdir();start=time.monotonic();shutil.copyfile(ROOT/'scripts/audit_pressure_oblique_every_step.py',DEST/'audit-script.py');run=json.loads((RUN/'run.json').read_text());prior=json.loads((PRIOR/'run.json').read_text());audit=json.loads(PRIOR_AUDIT.read_text());timed=json.loads((TIMED/'run.json').read_text());earlier=ROOT/'data/direct-flow-validation/pressure-oblique-every-step-audit-v1/audit.json';early=json.loads(earlier.read_text());assert len(run['cases'])==2 and audit['status']=='passed' and audit['audit_integrity']=='passed' and audit['run_sha256']==sha(PRIOR/'run.json')==run['prior_run_sha256'] and sha(PRIOR_AUDIT)==run['prior_audit_sha256'] and sha(TIMED/'run.json')==run['timed_run_sha256'] and early['status']=='passed' and early['run_sha256']==sha(RUN/'run.json')
 for f,h in run['source_sha256'].items():
  assert sha(RUN/'sources'/f)==h
  if f!='scripts/audit_pressure_oblique_every_step.py':assert sha(ROOT/f)==h
 results={};failed={}
 for factor in (2,4):
  name=f'{factor}x';row=run['cases'][name];p=RUN/name;source=TIMED/f'fractional-16-{factor}x-cpu';old=PRIOR/name
  for f,h in row['outputs'].items():assert sha(p/f)==h
  for f,h in prior['cases'][name]['outputs'].items():assert sha(old/f)==h
  for f,h in timed['runs'][source.name]['outputs'].items():assert sha(source/f)==h
  assert sha(RUN/(name+'.stdout'))==row['stdout_sha256'] and sha(RUN/(name+'.stderr'))==row['stderr_sha256']
  if row['exit_code']!=0 or row['timeout'] or row['rss_exceeded']:
   failed[name]={'exit_code':row['exit_code'],'stderr':(RUN/(name+'.stderr')).read_text()[:1000]};continue
  assert row['free_before_bytes']>=24*1024**2 and row['peak_rss_kib']<=2*1024*1024 and row['wall_s']<=180
  rec=json.loads((p/'report.json').read_text());r=json.loads((source/'report.json').read_text());assert rec['status']=='completed_to_saved_invalid_sample' and rec['target_step']==audit['results'][name]['sampled_step']
  with gzip.open(p/'trace.json.gz','rt') as f:trace=json.load(f)
  assert len(trace)==rec['target_step'] and [v['step'] for v in trace]==list(range(1,len(trace)+1))
  invalid=[t for t in trace if t['nonfinite'] or t['nonpositive']];over=[t for t in trace if t['maximum_mach_positive_density'] is not None and t['maximum_mach_positive_density']>.15];assert invalid and over and invalid[0]['step']==rec['first_invalid']['step'] and over[0]['step']==rec['first_mach_over_0_15']['step'] and abs(over[0]['maximum_mach_positive_density']-rec['first_mach_over_0_15']['maximum_mach'])<1e-12
  idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');before=gz(p/'first-before.f64.gz',19);after=gz(p/'first-invalid.f64.gz',19);mstate=gz(p/'first-mach.f64.gz',19);sample=gz(p/'sampled-invalid.f64.gz',19);saved=gz(old/'failed.f64.gz',19);assert len(initial)==len(before)==len(after)==len(mstate)==len(sample)==len(saved)==len(idx) and np.isfinite(initial).all() and np.all(initial+W>0) and np.isfinite(before).all() and np.all(before+W>0)
  applied,ids,dist=ratios(nodes,r,'wall_velocity');assert [x[0] for x in rec['wall_nodes']]==ids and np.allclose(rec['wall_velocity_ratios'],[d[2] for d in dist if d is not None],rtol=0,atol=1e-10)
  reference=component_step(before,src,nodes,idx,fractions,r,applied);finite=np.isfinite(reference)&np.isfinite(after);assert np.array_equal(np.isfinite(reference),np.isfinite(after));den=1e-12+1e-9*np.maximum(abs(reference[finite]),abs(after[finite]));stepfrac=float(np.max(abs(reference[finite]-after[finite])/den)) if finite.any() else 0.;assert stepfrac<=1.
  bad=~np.isfinite(after)|((after+W)<=0);where=np.argwhere(bad);assert len(where)>0;compact,q=map(int,where[0]);fi=rec['first_invalid'];ghosts={int(v) for v in nodes[:,0]};assert int(idx[compact])==fi['dense_cell'] and q==fi['direction'] and (int(idx[compact]) in ghosts)==fi['is_pressure_ghost'] and (int(idx[compact]) in ids)==fi['is_scaled_ghost'] and int(np.count_nonzero(~np.isfinite(after)))==fi['nonfinite'] and int(np.count_nonzero(np.isfinite(after+W)&((after+W)<=0)))==fi['nonpositive']
  if np.isfinite((after+W)[compact,q]):assert abs(float((after+W)[compact,q])-fi['population'])<=1e-12
  offset=float(np.float32(W.sum()-1));density=1+offset+mstate.sum(axis=1);valid=np.isfinite(density)&(density>0)&np.isfinite(mstate).all(axis=1);speed=np.full(len(idx),np.nan);speed[valid]=np.sqrt(3)*np.linalg.norm((mstate[valid]@C)/density[valid,None],axis=1);im=int(np.nanargmax(speed));fm=rec['first_mach_over_0_15'];assert abs(float(speed[im])-fm['maximum_mach'])<=1e-12 and int(idx[im])==fm['dense_cell'] and (int(idx[im]) in ghosts)==fm['is_pressure_ghost'] and (int(idx[im]) in ids)==fm['is_scaled_ghost']
  finite=np.isfinite(sample)&np.isfinite(saved);assert np.array_equal(np.isfinite(sample),np.isfinite(saved));den=1e-12+1e-9*np.maximum(abs(sample[finite]),abs(saved[finite]));replayfrac=float(np.max(abs(sample[finite]-saved[finite])/den)) if finite.any() else 0.;assert replayfrac<=1.
  fm_nodes=nodes[nodes[:,0]==fm['dense_cell']];assert len(fm_nodes)==1 and fm['is_pressure_ghost'];invalid_nodes=nodes[nodes[:,0]==fi['dense_cell']] if fi['is_pressure_ghost'] else np.empty((0,3),dtype='u4');assert len(invalid_nodes)==(1 if fi['is_pressure_ghost'] else 0);associated=int(invalid_nodes[0,1]) if fi['is_pressure_ghost'] else fi['dense_cell'];shared=associated==int(fm_nodes[0,1])
  results[name]={'first_invalid':fi,'first_invalid_time_s':fi['step']*r['timestep_s'],'first_mach_over_0_15':fm,'first_mach_time_s':fm['step']*r['timestep_s'],'first_mach_pressure_node':fm_nodes[0].tolist(),'first_invalid_pressure_node':invalid_nodes[0].tolist() if len(invalid_nodes) else None,'invalid_cell_or_node_selected_interior':associated,'shared_selected_interior':bool(shared),'original_sample_step':rec['target_step'],'independent_step_tolerance_fraction':stepfrac,'original_sample_replay_tolerance_fraction':replayfrac,'trace_steps':len(trace),'verified':True}
  assert fi==early['results'][name]['first_invalid'] and fm==early['results'][name]['first_mach_over_0_15']
 out={'schema':'pressure-oblique-every-step-audit-v2','status':'passed' if not failed and len(results)==2 else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(DEST/'audit-script.py'),'earlier_audit_sha256':sha(earlier),'results':results,'failed_runs':failed,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (DEST/'audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':out['status'],'results':results,'failed':failed}))
if __name__=='__main__':main()
