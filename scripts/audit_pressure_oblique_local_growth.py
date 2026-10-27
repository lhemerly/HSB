#!/usr/bin/env python3
"""Independent paired local trace and saved-state reconstruction audit."""
import gzip,json,math,resource,shutil,time
import numpy as np
from audit_pressure_oblique_wall_velocity_f64 import ratios
from audit_pressure_corner_wall_velocity_f64 import component_step
from audit_sparse_pressure_vulkan import C,W
from run_pressure_oblique_local_growth import ROOT,TIMED,PRIOR,PRIOR_AUDIT,OUT as RUN,sha
DEST=ROOT/'data/direct-flow-validation/pressure-oblique-local-growth-audit-v3'
def gz(path):
 with gzip.open(path,'rb') as f:return np.frombuffer(f.read(),dtype='<f8').reshape(-1,19)
def compare(a,b):
 finite=np.isfinite(a)&np.isfinite(b);assert np.array_equal(np.isfinite(a),np.isfinite(b));den=1e-12+1e-9*np.maximum(abs(a[finite]),abs(b[finite]));return float(np.max(abs(a[finite]-b[finite])/den)) if finite.any() else 0.
def main():
 DEST.mkdir();start=time.monotonic();shutil.copyfile(ROOT/'scripts/audit_pressure_oblique_local_growth.py',DEST/'audit-script.py');run=json.loads((RUN/'run.json').read_text());prior=json.loads((PRIOR/'run.json').read_text());audit=json.loads(PRIOR_AUDIT.read_text());timed=json.loads((TIMED/'run.json').read_text());earlier=ROOT/'data/direct-flow-validation/pressure-oblique-local-growth-audit-v1/audit.json';early=json.loads(earlier.read_text());assert len(run['cases'])==2 and audit['status']=='passed' and audit['audit_integrity']=='passed' and audit['run_sha256']==sha(PRIOR/'run.json')==run['prior_run_sha256'] and sha(PRIOR_AUDIT)==run['prior_audit_sha256'] and sha(TIMED/'run.json')==run['timed_run_sha256'] and early['status']=='passed' and early['run_sha256']==sha(RUN/'run.json')
 for f,h in run['source_sha256'].items():
  assert sha(RUN/'sources'/f)==h
  if f!='scripts/audit_pressure_oblique_local_growth.py':assert sha(ROOT/f)==h
 results={};failed={}
 for factor in (2,4):
  name=f'{factor}x';row=run['cases'][name];p=RUN/name;old=PRIOR/name;source=TIMED/f'fractional-16-{factor}x-cpu'
  for f,h in row['outputs'].items():assert sha(p/f)==h
  for f,h in prior['cases'][name]['outputs'].items():assert sha(old/f)==h
  for f,h in timed['runs'][source.name]['outputs'].items():assert sha(source/f)==h
  assert sha(RUN/(name+'.stdout'))==row['stdout_sha256'] and sha(RUN/(name+'.stderr'))==row['stderr_sha256']
  if row['exit_code']!=0 or row['timeout'] or row['rss_exceeded']:
   failed[name]={'exit_code':row['exit_code'],'stderr':(RUN/(name+'.stderr')).read_text()[:1000]};continue
  assert row['free_before_bytes']>=24*1024**2 and row['peak_rss_kib']<=2*1024*1024 and row['wall_s']<=180
  rec=json.loads((p/'report.json').read_text());r=json.loads((source/'report.json').read_text());previous=audit['results'][name];cross=previous['first_mach_over_0_15']['step'];invalid=previous['first_invalid']['step'];assert rec['mach_step']==cross and rec['invalid_step']==invalid and rec['targets_dense']==[1210,1211,1139]
  with gzip.open(p/'trace.json.gz','rt') as f:trace=json.load(f)
  assert len(trace)==invalid and [x['step'] for x in trace]==list(range(1,invalid+1)) and all(x['candidate_positive'] for x in trace[:-1]) and not trace[-1]['candidate_positive']
  idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');applied,ids,dist=ratios(nodes,r,'wall_velocity');assert [n[0] for n in rec['scaled_ghosts']]==ids and np.allclose(rec['wall_velocity_ratios'],[v[2] for v in dist if v is not None],rtol=0,atol=1e-10)
  snapshots={s:gz(p/(s+'.f64.gz')) for s in ('baseline-before-mach','baseline-mach','baseline-invalid','candidate-before-mach','candidate-mach','candidate-before-invalid','candidate-invalid')};assert all(len(x)==len(idx) for x in snapshots.values())
  steps={}
  for mode,pre,post,scale in [('baseline','baseline-before-mach','baseline-mach',np.ones(len(nodes))),('candidate-mach','candidate-before-mach','candidate-mach',applied),('candidate-invalid','candidate-before-invalid','candidate-invalid',applied)]:
   ref=component_step(snapshots[pre],src,nodes,idx,fractions,r,scale);error=compare(ref,snapshots[post]);assert error<=1.;steps[mode]=error
  # Independently evolve the unchanged mode through the whole interval and
  # inspect every population, rather than relying on the runner's assertion.
  independent=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');minimum=float(np.min(independent+W));baseline_check={};baseline_positive=True
  for t in range(1,invalid+1):
   independent=component_step(independent,src,nodes,idx,fractions,r,np.ones(len(nodes)))
   if not np.isfinite(independent).all() or np.any(independent+W<=0):baseline_positive=False;break
   minimum=min(minimum,float(np.min(independent+W)))
   if t==cross:baseline_check['mach_step_tolerance_fraction']=compare(independent,snapshots['baseline-mach'])
   if t==invalid:baseline_check['invalid_step_tolerance_fraction']=compare(independent,snapshots['baseline-invalid'])
  baseline_check.update({'positive_every_step':bool(baseline_positive),'minimum_population':minimum,'passed':bool(baseline_positive and {'mach_step_tolerance_fraction','invalid_step_tolerance_fraction'}<=baseline_check.keys() and all(v<=1. for k,v in baseline_check.items() if k.endswith('fraction')))})
  prior_match={}
  for current,previous_name in [('candidate-mach','first-mach'),('candidate-before-invalid','first-before'),('candidate-invalid','first-invalid')]:
   error=compare(snapshots[current],gz(old/(previous_name+'.f64.gz')));assert error<=1.;prior_match[current]=error
  assert all(np.isfinite(snapshots[k]).all() and np.all(snapshots[k]+W>0) for k in ('baseline-before-mach','baseline-mach','baseline-invalid','candidate-before-mach','candidate-mach','candidate-before-invalid')) and np.any(snapshots['candidate-invalid']+W<=0)
  pos={int(x):i for i,x in enumerate(idx)};selected=np.array([pos[d] for d in rec['targets_dense']]);offset=float(np.float32(W.sum()-1.))
  def local(state):
   g=state[selected];density=1+offset+g.sum(axis=1);velocity=(g@C)/density[:,None];return density,velocity
  for t,mode,key in [(cross,'baseline','baseline-mach'),(cross,'candidate','candidate-mach'),(invalid,'baseline','baseline-invalid'),(invalid,'candidate','candidate-invalid')]:
   density,velocity=local(snapshots[key]);saved=trace[t-1][mode];assert np.max(abs(density-np.asarray(saved['density'])))<=1e-12 and np.max(abs(velocity-np.asarray(saved['velocity_lattice'])))<=1e-12
  for item in trace:
   vals=[float(x-y) for a,b in zip(item['candidate']['velocity_lattice'],item['baseline']['velocity_lattice']) for x,y in zip(a,b)];norm=math.sqrt(math.fsum(v*v for v in vals));assert abs(norm-item['velocity_difference_norm_lattice'])<=1e-14
  window=[v for v in trace if cross-40<=v['step']<cross];assert len(window)==40 and rec['fit'] is not None and rec['fit']['steps']==[cross-40,cross-1];values=[v['velocity_difference_norm_lattice'] for v in window];assert all(math.isfinite(v) and v>0 for v in values);ys=[math.log(v) for v in values];xm=19.5;ym=math.fsum(ys)/40;slope=math.fsum((i-xm)*(y-ym) for i,y in enumerate(ys))/math.fsum((i-xm)**2 for i in range(40));intercept=ym-slope*xm;den=math.fsum((y-ym)**2 for y in ys);r2=1-math.fsum((y-(intercept+slope*i))**2 for i,y in enumerate(ys))/den if den else None;multiplier=math.exp(slope);assert abs(multiplier-rec['fit']['multiplier_per_step'])<=1e-12 and (r2 is None and rec['fit']['log_fit_r2'] is None or r2 is not None and abs(r2-rec['fit']['log_fit_r2'])<=1e-12)
  assert rec['fit']==early['results'][name]['fit'] and steps==early['results'][name]['independent_step_tolerance_fractions'] and prior_match==early['results'][name]['prior_state_tolerance_fractions']
  results[name]={'first_mach_step':cross,'first_invalid_step':invalid,'targets_dense':rec['targets_dense'],'fit':rec['fit'],'window_start_difference_lattice':values[0],'window_end_difference_lattice':values[-1],'independent_step_tolerance_fractions':steps,'independent_baseline':baseline_check,'prior_state_tolerance_fractions':prior_match,'verified':bool(baseline_check['passed'])}
 out={'schema':'pressure-oblique-local-growth-audit-v3','status':'passed' if not failed and len(results)==2 and all(v['verified'] for v in results.values()) else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(DEST/'audit-script.py'),'earlier_audit_sha256':sha(earlier),'results':results,'failed_runs':failed,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (DEST/'audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':out['status'],'results':results,'failed':failed}))
if __name__=='__main__':main()
