#!/usr/bin/env python3
"""Independently audit adaptive seeds and translating ABC lattice fields."""
import hashlib,json,shutil,time
from pathlib import Path
import numpy as np
from translated_abc_reference import field,identities
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT/'data/direct-flow-validation/adaptive-initializer-translating-abc-v1';OLD=ROOT/'data/direct-flow-validation/translated-abc-pressure-v2';OUT=ROOT/'data/direct-flow-validation/adaptive-initializer-translating-abc-audit-v1'
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8');WE=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f8');H=.004;RHO=1060.;NU=.004/1060.;T=.04;DRIFT=np.array([.003,-.002,.001]);CASES=[(12,41),(24,164),(48,653),(24,328),(24,656)]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def analytical(n,t):
 i=(np.arange(n)+.5)*2*np.pi/n;k=2*np.pi/H;z,y,x=np.meshgrid(i-k*DRIFT[2]*t,i-k*DRIFT[1]*t,i-k*DRIFT[0]*t,indexing='ij');decay=np.exp(-NU*k*k*t)
 b=decay*np.stack((.003*np.sin(z)+.005*np.cos(y),.004*np.sin(x)+.003*np.cos(z),.005*np.sin(y)+.004*np.cos(x)),axis=-1);energy=np.sum(b*b,axis=-1)
 return b+DRIFT,-.5*RHO*(energy-energy.mean()),b

def divergence(v,n):
 dx=H/n;div=sum((np.roll(v[...,k],-1,axis=2-k)-np.roll(v[...,k],1,axis=2-k))/(2*dx) for k in range(3));return float(H*np.sqrt(np.mean(div*div))/np.sqrt(np.mean(np.sum(v*v,axis=-1))))
OUT.mkdir();start=time.monotonic();run=json.loads((BASE/'run.json').read_text());prior=json.loads((OLD/'results.json').read_text());assert sha(OLD/'results.json')==run['original_results_sha256']
assert len(run['seeds'])==5 and len(run['runs'])==20
for s,h in run['source_sha256'].items():assert sha(BASE/'sources'/s)==h
for k,h in run['binary_sha256'].items():assert sha(BASE/f'{k}-executable')==h
oldrows={r['name']:r for r in prior['runs']};seed_metrics={};arrays={};metrics={};resources=[]
for n,steps in CASES:
 key=f'{n}-{steps}';info=run['seeds'][key];original=OLD/f'translated-abc-{key}-cpu/initial.f32';assert sha(original)==info['original_sha256']==oldrows[f'translated-abc-{key}-cpu']['output_sha256']['initial.f32']
 for kind in ('one','adaptive'):
  row=info['jobs'][kind];folder=BASE/f'seed-{key}-{kind}';assert row['status']=='completed' and not row['timed_out'] and row['peak_rss_kib']<=2*1024*1024
  for f,h in row['output_sha256'].items():assert sha(folder/f)==h
 original_f=np.fromfile(original,dtype='<f4').reshape(n,n,n,19).astype('f8');folder=BASE/f'seed-{key}-adaptive';final=np.fromfile(folder/'final.f64',dtype='<f8').reshape(original_f.shape);prev=np.fromfile(folder/'checkpoint.f64',dtype='<f8').reshape(original_f.shape);prevprev=np.fromfile(folder/'previous-checkpoint.f64',dtype='<f8').reshape(original_f.shape);rounded=np.fromfile(folder/'initial.f32',dtype='<f4').reshape(original_f.shape)
 assert np.array_equal(final.astype('f4'),rounded) and np.all(np.isfinite(final)) and np.all(final>0) and np.all(rounded>0)
 rho0=original_f.sum(-1);vel0=(original_f@C)/rho0[...,None];rho=final.sum(-1);vel=(final@C)/rho[...,None];rho32=rounded.astype('f8').sum(-1);v32=(rounded.astype('f8')@C)/rho32[...,None]
 vr0=float(np.max(np.abs(vel-vel0)));vr1=float(np.max(np.abs(v32-vel0)));mass=float(abs(rho.mean()/rho0.mean()-1));assert vr0<=1e-12 and vr1<=2e-7 and mass<=1e-12
 a=float(np.linalg.norm(final-prev)/np.linalg.norm(final-original_f));b=float(np.linalg.norm(prev-prevprev)/np.linalg.norm(prev-original_f));report=info['jobs']['adaptive']['report'];last=report['checkpoint_ratios'][-2:]
 assert abs(a-last[1]['ratio'])<1e-10 and abs(b-last[0]['ratio'])<1e-10
 assert (report['stop_reason']=='converged' and a<=1e-5 and b<=1e-5) or (report['stop_reason']=='fixed_fallback' and report['iterations_completed']==2*n*n and not (a<=1e-5 and b<=1e-5))
 # Independent vectorized stream, BGK collision, global density correction,
 # and velocity projection; no initializer implementation is called here.
 stream=np.empty_like(original_f)
 for q,(cx,cy,cz) in enumerate(C):stream[...,q]=np.roll(original_f[...,q],(int(cz),int(cy),int(cx)),axis=(0,1,2))
 r0=stream.sum(-1);momentum=stream@C;v=momentum/r0[...,None];cu=v@C.T;v2=np.sum(v*v,axis=-1);omega=float(np.float32(1/(.5+3*NU*(T/steps)/(H/n)**2)))
 eq=W*r0[...,None]*(1+3*cu+4.5*cu*cu-1.5*v2[...,None]);post=stream+omega*(eq-stream);rp=post.sum(-1);mp=post@C;dr=float(rho0.mean()-rp.mean());target=(rp+dr)[...,None]*vel0
 reconstructed=post+WE*(dr+3*((target-mp)@C.T))
 one=np.fromfile(BASE/f'seed-{key}-one/final.f64',dtype='<f8').reshape(original_f.shape);diff=float(np.max(np.abs(one-reconstructed)));assert diff<=1e-12
 seed_metrics[key]={'independent_one_step_max_abs':diff,'velocity_before_round_max':vr0,'velocity_after_round_max':vr1,'relative_mean_mass_error':mass,'last_checkpoint_ratios':[b,a],'stop_reason':report['stop_reason'],'iterations_completed':report['iterations_completed'],'max_iterations':2*n*n,'initialization_wall_seconds':info['jobs']['adaptive']['wall_seconds']}
 for variant in ('equilibrium','relaxed'):
  source=original if variant=='equilibrium' else folder/'initial.f32';seed=np.fromfile(source,dtype='<f4').reshape(original_f.shape)
  input_rho=seed.astype('f8').sum(-1);rvel=(seed.astype('f8')@C)/input_rho[...,None]*(H/n)/(T/steps);factor=(H/n/(T/steps))**2/3;p0=factor*RHO*(input_rho-input_rho.mean());analv0,analp0,b0=analytical(n,0.)
  initial_pressure_error=float(np.linalg.norm(p0-analp0)/np.linalg.norm(analp0));initial_velocity_error=float(np.linalg.norm(rvel-analv0)/np.linalg.norm(b0))
  for backend in ('cpu','vulkan'):
   name=f'run-{key}-{variant}-{backend}';row=run['runs'][name];assert row['status']=='completed' and row['exit_code']==0 and not row['timed_out'];assert row['seed_sha256']==sha(source)
   for f,h in row['output_sha256'].items():assert sha(BASE/name/f)==h
   rep=row['report'];shifted=np.fromfile(BASE/name/'initial-shifted.f32',dtype='<f4').reshape(seed.shape);assert np.array_equal(shifted.astype('f8')+W,seed.astype('f8'))
   g=np.fromfile(BASE/name/'final-shifted.f32',dtype='<f4').reshape(seed.shape).astype('f8');f=g+W;rr=f.sum(-1);vv=(f@C)/rr[...,None]*(H/n)/(T/steps);density=RHO*rr
   assert np.all(np.isfinite(f)) and np.all(f>0) and np.all(np.isfinite(vv)) and np.all(rr>0)
   dv=np.fromfile(BASE/name/'velocity.f64',dtype='<f8').reshape(vv.shape);dd=np.fromfile(BASE/name/'density.f64',dtype='<f8').reshape(rr.shape);field_err=max(float(np.max(np.abs(vv-dv))),float(np.max(np.abs(density-dd))));assert field_err<1e-9
   initial_mass=float(np.sum(shifted.astype('f8')+W));final_mass=float(np.sum(f));assert abs(initial_mass-rep['initial_mass_lattice'])<1e-5 and abs(final_mass-rep['final_mass_lattice'])<1e-5
   vref,pref,bref=analytical(n,T);prior_v,prior_p,_,_=field(n,T);assert np.max(np.abs(vref-prior_v))<1e-15 and np.max(np.abs(pref-prior_p))<1e-14
   p=factor*(density-density.mean());vn=np.linalg.norm(bref);pn=np.linalg.norm(pref)
   metrics[name]={'velocity_relative_fluctuating':float(np.linalg.norm(vv-vref)/vn),'lattice_pressure_relative':float(np.linalg.norm(p-pref)/pn),'signed_mass_drift':float(final_mass/initial_mass-1),'max_mach':rep['maximum_mach'],'divergence':divergence(vv,n),'initial_pressure_relative':initial_pressure_error,'initial_velocity_relative_fluctuating':initial_velocity_error,'field_reconstruction_max':field_err,'seed_sha256':row['seed_sha256']}
   arrays[name]={'v':vv,'p':p,'vn':vn,'pn':pn}
   resources.append(row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['gpu_resource_passed'] and not row['rss_exceeded'])
gates={};summaries={};parity={}
for variant in ('equilibrium','relaxed'):
 for backend in ('cpu','vulkan'):
  names=[f'run-{n}-{s}-{variant}-{backend}' for n,s in CASES];grid=[metrics[k] for k in names[:3]];ve=[x['velocity_relative_fluctuating'] for x in grid];pe=[x['lattice_pressure_relative'] for x in grid]
  q=[arrays[k] for k in [names[1],names[3],names[4]]];vd=[float(np.linalg.norm(q[i]['v']-q[i+1]['v'])/q[0]['vn']) for i in (0,1)];pd=[float(np.linalg.norm(q[i]['p']-q[i+1]['p'])/q[0]['pn']) for i in (0,1)]
  prefix=f'{variant}_{backend}';gates[prefix+'_fine_accuracy']=ve[-1]<=.01 and pe[-1]<=.05 and grid[-1]['divergence']<=.05
  gates[prefix+'_velocity_refinement']=ve[0]>ve[1]>ve[2];gates[prefix+'_pressure_refinement']=pe[0]>pe[1]>pe[2]
  gates[prefix+'_velocity_sensitivity']=vd[1]<=.02 and vd[1]<=vd[0];gates[prefix+'_pressure_sensitivity']=pd[1]<=.05 and pd[1]<=pd[0]
  gates[prefix+'_mass_mach']=all(abs(metrics[k]['signed_mass_drift'])<=.002 and metrics[k]['max_mach']<=.15 for k in names)
  if variant=='relaxed':gates[prefix+'_fine_pressure_not_worse']=pe[-1]<=metrics[f'run-48-653-equilibrium-{backend}']['lattice_pressure_relative']
  summaries[prefix]={'velocity_errors':ve,'pressure_errors':pe,'velocity_time_differences':vd,'pressure_time_differences':pd}
for n,s in CASES:
 for variant in ('equilibrium','relaxed'):
  a=f'run-{n}-{s}-{variant}-cpu';b=f'run-{n}-{s}-{variant}-vulkan';av=arrays[a];bv=arrays[b];v=float(np.linalg.norm(av['v']-bv['v'])/av['vn']);p=float(np.linalg.norm(av['p']-bv['p'])/av['pn']);mx=float(np.max(np.abs(av['v']-bv['v'])));same=metrics[a]['seed_sha256']==metrics[b]['seed_sha256'];parity[f'{n}-{s}-{variant}']={'velocity':v,'pressure':p,'maximum_velocity_m_s':mx,'same_seed':same};gates[f'parity_{n}_{s}_{variant}']=same and v<=.005 and p<=.01 and mx<=1e-4
gates['all_seeds']=all(x['passed'] for x in run['seeds'].values());gates['resources']=all(resources) and all(j['wall_seconds']<=120 and j['peak_rss_kib']<=2*1024*1024 for seed in run['seeds'].values() for j in seed['jobs'].values()) and run['campaign_seconds']<=1800 and sum(p.stat().st_size for p in BASE.rglob('*') if p.is_file())<=1024**3
output={'schema':'adaptive-initializer-translating-abc-audit-v1','overall_passed':all(gates.values()),'gates':gates,'summaries':summaries,'metrics':metrics,'seed_metrics':seed_metrics,'parity':parity,'run_sha256':sha(BASE/'run.json'),'audit_sha256':sha(Path(__file__)),'wall_seconds':time.monotonic()-start,'scope':'Already observed translating periodic ABC field; no clinical or independent-anatomy acceptance.'}
(OUT/'audit.json').write_text(json.dumps(output,indent=2)+'\n');shutil.copy2(Path(__file__),OUT/'audit_adaptive_initializer_translating_abc.py')
print(json.dumps({'passed':output['overall_passed'],'failed_gates':[k for k,v in gates.items() if not v],'summaries':summaries,'seed_48':seed_metrics['48-653']},indent=2))
