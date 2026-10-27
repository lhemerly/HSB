#!/usr/bin/env python3
"""Independent moment projection, state reconstruction and ABC comparisons."""
import hashlib,json,shutil,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/direct-flow-validation';BASE=DATA/'pressure-reanchored-relaxed-v2';DRIFT=DATA/'adaptive-initializer-translating-abc-v1';ZERO=DATA/'adaptive-initializer-drift-isolation-v1';OLD=DATA/'translated-abc-pressure-v2';OUT=DATA/'pressure-reanchored-relaxed-audit-v2'
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8');WE=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f8');H=.004;RHO=1060.;NU=.004/1060.;T=.04;U=np.array([.003,-.002,.001]);CASES=[('drift',12,41),('drift',24,164),('drift',48,653),('drift',24,328),('drift',24,656),('zero',12,41),('zero',24,164),('zero',48,653)]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def analytical(family,n,t):
 drift=U if family=='drift' else np.zeros(3);i=(np.arange(n)+.5)*2*np.pi/n;k=2*np.pi/H;z,y,x=np.meshgrid(i-k*drift[2]*t,i-k*drift[1]*t,i-k*drift[0]*t,indexing='ij');b=np.exp(-NU*k*k*t)*np.stack((.003*np.sin(z)+.005*np.cos(y),.004*np.sin(x)+.003*np.cos(z),.005*np.sin(y)+.004*np.cos(x)),axis=-1);e=np.sum(b*b,axis=-1)
 return b+drift,-.5*RHO*(e-e.mean()),b
def divergence(v,n):
 h=H/n;d=sum((np.roll(v[...,k],-1,axis=2-k)-np.roll(v[...,k],1,axis=2-k))/(2*h) for k in range(3));return float(H*np.sqrt(np.mean(d*d))/np.sqrt(np.mean(np.sum(v*v,axis=-1))))
OUT.mkdir();start=time.monotonic();run=json.loads((BASE/'run.json').read_text());prior={};audits={}
for fam,base,auditdir in [('drift',DRIFT,'adaptive-initializer-translating-abc-audit-v1'),('zero',ZERO,'adaptive-initializer-drift-isolation-audit-v1')]:
 prior[fam]=json.loads((base/'run.json').read_text());audits[fam]=json.loads((DATA/auditdir/'audit.json').read_text());assert sha(base/'run.json')==run['prior_run_sha256'][fam]==audits[fam]['run_sha256'] and sha(DATA/auditdir/'audit.json')==run['prior_audit_sha256'][fam]
assert len(run['seeds'])==8 and len(run['runs'])==16
for s,h in run['source_sha256'].items():assert sha(BASE/'sources'/s)==h
for k,h in run['binary_sha256'].items():assert sha(BASE/f'{k}-executable')==h
metrics={};arrays={};seed_metrics={};controls={};resources=[]
for family,n,steps in CASES:
 key=f'{n}-{steps}';seedkey=f'{family}-{key}';info=run['seeds'][seedkey];assert info['passed'];pbase=DRIFT if family=='drift' else ZERO
 original=OLD/f'translated-abc-{key}-cpu/initial.f32' if family=='drift' else ZERO/f'generate-{key}/initial.f32';relaxed=pbase/f'seed-{key}-adaptive/final.f64'
 assert sha(original)==info['original_sha256'] and sha(relaxed)==info['relaxed_sha256']==prior[family]['seeds'][key]['jobs']['adaptive']['output_sha256']['final.f64']
 job=info['job'];folder=BASE/f'seed-{family}-{key}';assert job['status']=='completed' and not job['timed_out'] and job['peak_rss_kib']<=2*1024*1024
 for f,h in job['output_sha256'].items():assert sha(folder/f)==h
 a=np.fromfile(original,dtype='<f4').reshape(n,n,n,19).astype('f8');b=np.fromfile(relaxed,dtype='<f8').reshape(a.shape);rho=a.sum(-1);moment=a@C;rb=b.sum(-1);mb=b@C;dr=rho-rb;dm=moment-mb
 expected=np.empty_like(b)
 for q,c in enumerate(C):expected[...,q]=b[...,q]+WE[q]*(dr+3*sum(float(c[j])*dm[...,j] for j in range(3)))
 actual=np.fromfile(folder/'projected.f64',dtype='<f8').reshape(a.shape);rounded=np.fromfile(folder/'initial.f32',dtype='<f4').reshape(a.shape);diff=float(np.max(np.abs(actual-expected)));assert diff<=1e-12 and np.array_equal(expected.astype('f4'),rounded) and np.all(actual>0) and np.all(rounded>0)
 ar=actual.sum(-1);am=actual@C;fr=rounded.astype('f8').sum(-1);fm=rounded.astype('f8')@C;precise=max(float(np.max(np.abs(ar-rho))),float(np.max(np.abs(am-moment))));rounderr=max(float(np.max(np.abs(fr-rho))),float(np.max(np.abs(fm-moment))));kinetic=float(np.linalg.norm(actual-a));assert precise<=1e-12 and rounderr<=2e-7 and kinetic>0
 seed_metrics[seedkey]={'max_projection_f64_difference':diff,'max_moment_error_f64':precise,'max_moment_error_f32':rounderr,'population_difference_l2':kinetic,'wall_seconds':job['wall_seconds']};resources.append(job['wall_seconds']<=120 and not job['rss_exceeded'])
 v0,p0,b0=analytical(family,n,0.);factor=(H/n/(T/steps))**2/3;initial_p=factor*RHO*(fr-fr.mean());initp=float(np.linalg.norm(initial_p-p0)/np.linalg.norm(p0))
 for backend in ('cpu','vulkan'):
  name=f'run-{family}-{key}-{backend}';row=run['runs'][name];assert row['status']=='completed' and row['exit_code']==0 and not row['timed_out'] and row['seed_sha256']==sha(folder/'initial.f32')
  for f,h in row['output_sha256'].items():assert sha(BASE/name/f)==h
  rep=row['report'];shift=np.fromfile(BASE/name/'initial-shifted.f32',dtype='<f4').reshape(a.shape);assert np.array_equal(shift.astype('f8')+W,rounded.astype('f8'))
  g=np.fromfile(BASE/name/'final-shifted.f32',dtype='<f4').reshape(a.shape).astype('f8');dist=g+W;density=dist.sum(-1);v=(dist@C)/density[...,None]*(H/n)/(T/steps);assert np.all(np.isfinite(dist)) and np.all(dist>0) and np.all(density>0) and np.all(np.isfinite(v))
  savedv=np.fromfile(BASE/name/'velocity.f64',dtype='<f8').reshape(v.shape);savedd=np.fromfile(BASE/name/'density.f64',dtype='<f8').reshape(density.shape);ferr=max(float(np.max(np.abs(savedv-v))),float(np.max(np.abs(savedd-RHO*density))));assert ferr<1e-9
  initialmass=float(np.sum(shift.astype('f8')+W));endmass=float(np.sum(dist));assert abs(initialmass-rep['initial_mass_lattice'])<1e-5 and abs(endmass-rep['final_mass_lattice'])<1e-5
  rv,rp,rb=analytical(family,n,T);p=factor*RHO*(density-density.mean());vn=np.linalg.norm(rb);pn=np.linalg.norm(rp)
  metrics[name]={'velocity_relative_fluctuating':float(np.linalg.norm(v-rv)/vn),'pressure_relative':float(np.linalg.norm(p-rp)/pn),'initial_pressure_relative':initp,'mass_drift':float(abs(endmass/initialmass-1)),'maximum_mach':rep['maximum_mach'],'divergence':divergence(v,n),'field_reconstruction_max':ferr,'seed_sha256':row['seed_sha256']};arrays[name]={'v':v,'p':p,'vn':vn,'pn':pn}
  resources.append(row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['gpu_resource_passed'] and not row['rss_exceeded'])
  # Recompute each archived equilibrium/relaxed comparator, rather than only
  # trusting its displayed metric in the prior audit.
  for variant in ('equilibrium','relaxed'):
   oldname=f'run-{key}-{variant}-{backend}';oldrow=prior[family]['runs'][oldname]
   for file in ('velocity.f64','density.f64'):assert sha(pbase/oldname/file)==oldrow['output_sha256'][file]
   ov=np.fromfile(pbase/oldname/'velocity.f64',dtype='<f8').reshape(v.shape);od=np.fromfile(pbase/oldname/'density.f64',dtype='<f8').reshape(density.shape);op=factor*(od-od.mean());ev=float(np.linalg.norm(ov-rv)/vn);ep=float(np.linalg.norm(op-rp)/pn)
   prior_metric=audits[family]['metrics'][oldname];prev_v=prior_metric['velocity_relative_fluctuating'] if family=='drift' else prior_metric['velocity_relative'];prev_p=prior_metric['lattice_pressure_relative'] if family=='drift' else prior_metric['pressure_relative'];assert abs(ev-prev_v)<1e-10 and abs(ep-prev_p)<1e-10
   controls[f'{family}-{key}-{variant}-{backend}']={'velocity_relative_fluctuating':ev,'pressure_relative':ep}
gates={};summaries={};parity={}
for family in ('drift','zero'):
 for backend in ('cpu','vulkan'):
  names=[f'run-{family}-{n}-{s}-{backend}' for n,s in [(12,41),(24,164),(48,653)]];v=[metrics[k]['velocity_relative_fluctuating'] for k in names];p=[metrics[k]['pressure_relative'] for k in names];tag=f'{family}_{backend}';allnames=[f'run-{f}-{n}-{s}-{backend}' for f,n,s in CASES if f==family]
  gates[tag+'_fine_accuracy']=v[-1]<=.01 and p[-1]<=.05 and metrics[names[-1]]['divergence']<=.05;gates[tag+'_velocity_refinement']=v[0]>v[1]>v[2];gates[tag+'_pressure_refinement']=p[0]>p[1]>p[2]
  gates[tag+'_mass_mach']=all(metrics[k]['mass_drift']<=.002 and metrics[k]['maximum_mach']<=.15 for k in allnames)
  gates[tag+'_fine_pressure_not_worse']=p[-1]<=controls[f'{family}-48-653-equilibrium-{backend}']['pressure_relative']
  if family=='drift':
   d=[arrays[f'run-drift-24-{s}-{backend}'] for s in (164,328,656)];vd=[float(np.linalg.norm(d[i]['v']-d[i+1]['v'])/d[0]['vn']) for i in (0,1)];pd=[float(np.linalg.norm(d[i]['p']-d[i+1]['p'])/d[0]['pn']) for i in (0,1)];gates[tag+'_velocity_time']=vd[1]<=.02 and vd[1]<=vd[0];gates[tag+'_pressure_time']=pd[1]<=.05 and pd[1]<=pd[0]
  else:vd=[];pd=[]
  summaries[tag]={'velocity_errors':v,'pressure_errors':p,'velocity_time_differences':vd,'pressure_time_differences':pd}
for family,n,s in CASES:
 a=f'run-{family}-{n}-{s}-cpu';b=f'run-{family}-{n}-{s}-vulkan';x=arrays[a];y=arrays[b];v=float(np.linalg.norm(x['v']-y['v'])/x['vn']);p=float(np.linalg.norm(x['p']-y['p'])/x['pn']);mx=float(np.max(np.abs(x['v']-y['v'])));same=metrics[a]['seed_sha256']==metrics[b]['seed_sha256'];parity[f'{family}-{n}-{s}']={'velocity':v,'pressure':p,'maximum_velocity_m_s':mx,'same_seed':same};gates[f'parity_{family}_{n}_{s}']=same and v<=.005 and p<=.01 and mx<=1e-4
gates['seeds']=all(v['passed'] for v in run['seeds'].values());gates['resources']=all(resources) and run['campaign_seconds']<=1800 and sum(p.stat().st_size for p in BASE.rglob('*') if p.is_file())<=1024**3
out={'schema':'pressure-reanchored-relaxed-audit-v2','overall_passed':all(gates.values()),'gates':gates,'summaries':summaries,'metrics':metrics,'controls':controls,'seed_metrics':seed_metrics,'parity':parity,'run_sha256':sha(BASE/'run.json'),'audit_sha256':sha(Path(__file__)),'wall_seconds':time.monotonic()-start,'scope':'Previously observed synthetic periodic fields; no independent or clinical acceptance.'}
(OUT/'audit.json').write_text(json.dumps(out,indent=2)+'\n');shutil.copy2(Path(__file__),OUT/'audit_pressure_reanchored_initializer.py')
print(json.dumps({'passed':out['overall_passed'],'failed_gates':[k for k,v in gates.items() if not v],'summaries':summaries},indent=2))
