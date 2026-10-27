#!/usr/bin/env python3
"""Independent matched-drift seed, collision and analytical-field audit."""
import hashlib,json,shutil,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT/'data/direct-flow-validation/adaptive-initializer-drift-isolation-v1';PREV=ROOT/'data/direct-flow-validation/adaptive-initializer-translating-abc-v1';PREVAUDIT=ROOT/'data/direct-flow-validation/adaptive-initializer-translating-abc-audit-v1';OLD=ROOT/'data/direct-flow-validation/translated-abc-pressure-v2';OUT=ROOT/'data/direct-flow-validation/adaptive-initializer-drift-isolation-audit-v1'
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8');WE=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f8');H=.004;RHO=1060.;NU=.004/1060.;T=.04;DRIFT=np.array([.003,-.002,.001]);CASES=[(12,41),(24,164),(48,653)]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def analytic(n,t):
 i=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(i,i,i,indexing='ij');decay=np.exp(-NU*(2*np.pi/H)**2*t);b=decay*np.stack((.003*np.sin(z)+.005*np.cos(y),.004*np.sin(x)+.003*np.cos(z),.005*np.sin(y)+.004*np.cos(x)),axis=-1);e=np.sum(b*b,axis=-1)
 return b,-.5*RHO*(e-e.mean())
def div(v,n):
 dx=H/n;d=sum((np.roll(v[...,k],-1,axis=2-k)-np.roll(v[...,k],1,axis=2-k))/(2*dx) for k in range(3));return float(H*np.sqrt(np.mean(d*d))/np.sqrt(np.mean(np.sum(v*v,axis=-1))))
OUT.mkdir();start=time.monotonic();r=json.loads((BASE/'run.json').read_text());prior=json.loads((PREV/'run.json').read_text());prioraudit=json.loads((PREVAUDIT/'audit.json').read_text());assert sha(PREV/'run.json')==r['previous_run_sha256']==prioraudit['run_sha256'] and sha(PREVAUDIT/'audit.json')==r['previous_audit_sha256'] and sha(OLD/'results.json')==r['original_results_sha256']
assert len(r['seeds'])==3 and len(r['runs'])==12
for s,h in r['source_sha256'].items():assert sha(BASE/'sources'/s)==h
for k,h in r['binary_sha256'].items():assert sha(BASE/f'{k}-executable')==h
seed_metrics={};metrics={};arrays={};pair_metrics={};resources=[]
for n,steps in CASES:
 key=f'{n}-{steps}';info=r['seeds'][key];assert info['passed'] and info['initial_pair']['passed']
 old_path=OLD/f'translated-abc-{key}-cpu/initial.f32';assert sha(old_path)==info['drifting_seed_sha256']==prior['seeds'][key]['original_sha256']
 for kind in ('generator','one','adaptive'):
  job=info['jobs'][kind];name=(f'generate-{key}' if kind=='generator' else f'seed-{key}-{kind}');assert job['status']=='completed' and not job['timed_out'] and job['peak_rss_kib']<=2*1024*1024
  for f,h in job['output_sha256'].items():assert sha(BASE/name/f)==h
  resources.append(job['wall_seconds']<=120 and not job['rss_exceeded'])
 zero=BASE/f'generate-{key}/initial.f32';orig=np.fromfile(zero,dtype='<f4').reshape(n,n,n,19).astype('f8');drifting=np.fromfile(old_path,dtype='<f4').reshape(orig.shape).astype('f8');rho0=orig.sum(-1);rhod=drifting.sum(-1);u0=(orig@C)/rho0[...,None]*(H/n)/(T/steps);ud=(drifting@C)/rhod[...,None]*(H/n)/(T/steps);vref,pref=analytic(n,0.);p_factor=(H/n/(T/steps))**2/3*RHO
 pairp=float(np.linalg.norm(p_factor*((rhod-rhod.mean())-(rho0-rho0.mean())))/np.linalg.norm(pref));pairv=float(np.linalg.norm((ud-DRIFT)-u0)/np.linalg.norm(vref));assert pairp<=.01 and pairv<=1e-5 and abs(pairp-info['initial_pair']['pressure_difference_norm'])<1e-12 and abs(pairv-info['initial_pair']['fluctuating_velocity_difference_norm'])<1e-12
 pair_metrics[key]={'pressure_difference_norm':pairp,'fluctuating_velocity_difference_norm':pairv}
 folder=BASE/f'seed-{key}-adaptive';final=np.fromfile(folder/'final.f64',dtype='<f8').reshape(orig.shape);prev=np.fromfile(folder/'checkpoint.f64',dtype='<f8').reshape(orig.shape);prevprev=np.fromfile(folder/'previous-checkpoint.f64',dtype='<f8').reshape(orig.shape);rounded=np.fromfile(folder/'initial.f32',dtype='<f4').reshape(orig.shape)
 assert np.array_equal(final.astype('f4'),rounded) and np.all(np.isfinite(final)) and np.all(final>0) and np.all(rounded>0)
 vt=(orig@C)/rho0[...,None];rf=final.sum(-1);vf=(final@C)/rf[...,None];rr=rounded.astype('f8').sum(-1);vr=(rounded.astype('f8')@C)/rr[...,None]
 vb=float(np.max(np.abs(vf-vt)));va=float(np.max(np.abs(vr-vt)));mass=float(abs(rf.mean()/rho0.mean()-1));assert vb<=1e-12 and va<=2e-7 and mass<=1e-12
 last=float(np.linalg.norm(final-prev)/np.linalg.norm(final-orig));previous=float(np.linalg.norm(prev-prevprev)/np.linalg.norm(prev-orig));rep=info['jobs']['adaptive']['report'];assert abs(last-rep['checkpoint_ratios'][-1]['ratio'])<1e-10 and abs(previous-rep['checkpoint_ratios'][-2]['ratio'])<1e-10
 assert (rep['stop_reason']=='converged' and last<=1e-5 and previous<=1e-5) or (rep['stop_reason']=='fixed_fallback' and rep['iterations_completed']==2*n*n and not (last<=1e-5 and previous<=1e-5))
 stream=np.empty_like(orig)
 for q,(cx,cy,cz) in enumerate(C):stream[...,q]=np.roll(orig[...,q],(int(cz),int(cy),int(cx)),axis=(0,1,2))
 rs=stream.sum(-1);ms=stream@C;vs=ms/rs[...,None];cu=vs@C.T;v2=np.sum(vs*vs,axis=-1);omega=float(np.float32(1/(.5+3*NU*(T/steps)/(H/n)**2)))
 eq=W*rs[...,None]*(1+3*cu+4.5*cu*cu-1.5*v2[...,None]);post=stream+omega*(eq-stream);rp=post.sum(-1);mp=post@C;dr=float(rho0.mean()-rp.mean());target=(rp+dr)[...,None]*vt;recon=post+WE*(dr+3*((target-mp)@C.T));one=np.fromfile(BASE/f'seed-{key}-one/final.f64',dtype='<f8').reshape(orig.shape);onediff=float(np.max(np.abs(one-recon)));assert onediff<=1e-12
 drift_relaxed=PREV/f'seed-{key}-adaptive/initial.f32';assert sha(drift_relaxed)==prior['seeds'][key]['jobs']['adaptive']['output_sha256']['initial.f32'];df=np.fromfile(drift_relaxed,dtype='<f4').reshape(orig.shape).astype('f8');drho=df.sum(-1);pdrift=p_factor*(drho-drho.mean());pzero=p_factor*(rr-rr.mean());drift_error=float(np.linalg.norm(pdrift-pref)/np.linalg.norm(pref));zero_error=float(np.linalg.norm(pzero-pref)/np.linalg.norm(pref));
 assert abs(drift_error-prioraudit['metrics'][f'run-{key}-relaxed-cpu']['initial_pressure_relative'])<1e-12
 seed_metrics[key]={'one_step_max_abs':onediff,'velocity_before_round':vb,'velocity_after_round':va,'mass_relative_error':mass,'ratios':[previous,last],'iterations_completed':rep['iterations_completed'],'stop_reason':rep['stop_reason'],'zero_drift_initial_pressure_error':zero_error,'drift_initial_pressure_error':drift_error,'initial_pressure_error_ratio':zero_error/drift_error if drift_error else None,'initialization_wall_seconds':info['jobs']['adaptive']['wall_seconds']}
 for variant in ('equilibrium','relaxed'):
  source=zero if variant=='equilibrium' else folder/'initial.f32';seed=np.fromfile(source,dtype='<f4').reshape(orig.shape)
  for backend in ('cpu','vulkan'):
   name=f'run-{key}-{variant}-{backend}';row=r['runs'][name];assert row['status']=='completed' and row['seed_sha256']==sha(source) and not row['timed_out']
   for f,h in row['output_sha256'].items():assert sha(BASE/name/f)==h
   report=row['report'];initial=np.fromfile(BASE/name/'initial-shifted.f32',dtype='<f4').reshape(seed.shape);assert np.array_equal(initial.astype('f8')+W,seed.astype('f8'))
   g=np.fromfile(BASE/name/'final-shifted.f32',dtype='<f4').reshape(seed.shape).astype('f8');f=g+W;density=f.sum(-1);velocity=(f@C)/density[...,None]*(H/n)/(T/steps);assert np.all(np.isfinite(f)) and np.all(f>0) and np.all(density>0)
   sv=np.fromfile(BASE/name/'velocity.f64',dtype='<f8').reshape(velocity.shape);sd=np.fromfile(BASE/name/'density.f64',dtype='<f8').reshape(density.shape);diff=max(float(np.max(np.abs(sv-velocity))),float(np.max(np.abs(sd-RHO*density))));assert diff<1e-9
   initmass=float(np.sum(initial.astype('f8')+W));endmass=float(np.sum(f));assert abs(initmass-report['initial_mass_lattice'])<1e-5 and abs(endmass-report['final_mass_lattice'])<1e-5
   refv,refp=analytic(n,T);p=p_factor*(density-density.mean());vn=np.linalg.norm(refv);pn=np.linalg.norm(refp)
   metrics[name]={'velocity_relative':float(np.linalg.norm(velocity-refv)/vn),'pressure_relative':float(np.linalg.norm(p-refp)/pn),'mass_drift':float(abs(endmass/initmass-1)),'maximum_mach':report['maximum_mach'],'divergence':div(velocity,n),'seed_sha256':row['seed_sha256'],'field_reconstruction_max':diff};arrays[name]={'v':velocity,'p':p,'vn':vn,'pn':pn}
   resources.append(row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['gpu_resource_passed'] and not row['rss_exceeded'])
gates={};summaries={};parity={}
for variant in ('equilibrium','relaxed'):
 for backend in ('cpu','vulkan'):
  names=[f'run-{n}-{s}-{variant}-{backend}' for n,s in CASES];vv=[metrics[k]['velocity_relative'] for k in names];pp=[metrics[k]['pressure_relative'] for k in names];tag=f'{variant}_{backend}'
  gates[tag+'_fine_accuracy']=vv[-1]<=.01 and pp[-1]<=.05 and metrics[names[-1]]['divergence']<=.05
  gates[tag+'_velocity_refinement']=vv[0]>vv[1]>vv[2];gates[tag+'_pressure_refinement']=pp[0]>pp[1]>pp[2]
  gates[tag+'_mass_mach']=all(metrics[k]['mass_drift']<=.002 and metrics[k]['maximum_mach']<=.15 for k in names)
  if variant=='relaxed':gates[tag+'_fine_pressure_not_worse']=pp[-1]<=metrics['run-48-653-equilibrium-'+backend]['pressure_relative']
  summaries[tag]={'velocity_errors':vv,'pressure_errors':pp}
for n,s in CASES:
 for variant in ('equilibrium','relaxed'):
  c=f'run-{n}-{s}-{variant}-cpu';g=f'run-{n}-{s}-{variant}-vulkan';a=arrays[c];b=arrays[g];v=float(np.linalg.norm(a['v']-b['v'])/a['vn']);p=float(np.linalg.norm(a['p']-b['p'])/a['pn']);mx=float(np.max(np.abs(a['v']-b['v'])));same=metrics[c]['seed_sha256']==metrics[g]['seed_sha256'];parity[f'{n}-{s}-{variant}']={'velocity':v,'pressure':p,'maximum_velocity_m_s':mx,'same_seed':same};gates[f'parity_{n}_{s}_{variant}']=same and v<=.005 and p<=.01 and mx<=1e-4
gates['all_seed_and_pair_checks']=all(v['passed'] and v['initial_pair']['passed'] for v in r['seeds'].values());gates['resources']=all(resources) and r['campaign_seconds']<=1800 and sum(p.stat().st_size for p in BASE.rglob('*') if p.is_file())<=1024**3
ratio=seed_metrics['48-653']['initial_pressure_error_ratio'];hypothesis={'threshold_ratio':.25,'observed_ratio':ratio,'supported_by_this_pair':ratio is not None and ratio<=.25}
out={'schema':'adaptive-initializer-drift-isolation-audit-v1','solver_checks_passed':all(gates.values()),'gates':gates,'hypothesis':hypothesis,'summaries':summaries,'metrics':metrics,'seed_metrics':seed_metrics,'pair_metrics':pair_metrics,'parity':parity,'run_sha256':sha(BASE/'run.json'),'audit_sha256':sha(Path(__file__)),'wall_seconds':time.monotonic()-start,'scope':'One matched synthetic drift pair; no general Galilean, anatomical or clinical acceptance.'}
(OUT/'audit.json').write_text(json.dumps(out,indent=2)+'\n');shutil.copy2(Path(__file__),OUT/'audit_adaptive_initializer_drift_isolation.py')
print(json.dumps({'solver_checks_passed':out['solver_checks_passed'],'failed_gates':[k for k,v in gates.items() if not v],'hypothesis':hypothesis,'summaries':summaries,'fine_seed':seed_metrics['48-653']},indent=2))
