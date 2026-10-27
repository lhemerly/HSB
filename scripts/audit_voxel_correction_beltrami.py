#!/usr/bin/env python3
"""Independent array reconstruction and fixed Beltrami correction gates."""
import hashlib,json,shutil,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT/'data/direct-flow-validation/voxel-correction-beltrami-v1';OLD=ROOT/'data/direct-flow-validation/beltrami-v1';REF=ROOT/'data/direct-flow-validation/centered-vulkan-v1';OUT=ROOT/'data/direct-flow-validation/voxel-correction-beltrami-audit-v2'
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8');H=.004;RHO=1060.;NU=.004/1060.
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def exact(n,t):
 phase=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(phase,phase,phase,indexing='ij');amp=.005*np.exp(-NU*(2*np.pi/H)**2*t)
 u=amp*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1);speed=(u*u).sum(-1)
 return u,-RHO/2*(speed-speed.mean())
def divergence(v):
 n=v.shape[0];dx=H/n;d=sum((np.roll(v[...,k],-1,axis=2-k)-np.roll(v[...,k],1,axis=2-k))/(2*dx) for k in range(3));return float(H*np.sqrt(np.mean(d*d))/np.sqrt(np.mean(np.sum(v*v,axis=-1))))
OUT.mkdir();start=time.monotonic();run=json.loads((BASE/'run.json').read_text());old=json.loads((OLD/'results.json').read_text());reference=json.loads((REF/'results.json').read_text())
assert len(run['runs'])==20 and len(run['one_step'])==4 and sha(OLD/'results.json')==run['baseline_results_sha256'] and sha(REF/'results.json')==run['reference_results_sha256']
assert sha(BASE/'fixture')==run['executable_sha256']
for s,h in run['sources'].items():assert sha(BASE/'sources'/s)==h
oldrows={r['name']:r for r in old['runs']};refrows={r['name']:r for r in reference['runs']};cases=[(8,23),(16,91),(32,363),(16,182),(16,364)]
outputs={};metrics={};resources={};baseline={}
for name,row in run['runs'].items():
 assert row['status']=='completed' and row['exit_code']==0 and not row['timed_out'] and row['report']['commit_passed']
 for f,h in row['output_sha256'].items():assert sha(BASE/name/f)==h
 rep=row['report'];n=rep['n'];s=rep['total_steps'];inp=OLD/f'beltrami-{n}-{s}-cpu/initial.f32';assert sha(inp)==row['initial_sha256']==oldrows[f'beltrami-{n}-{s}-cpu']['output_sha256']['initial.f32']
 f=np.fromfile(inp,dtype='<f4').reshape(n,n,n,19);g=np.fromfile(BASE/name/'initial-shifted.f32',dtype='<f4').reshape(f.shape)
 assert np.array_equal(f.astype('f8'),g.astype('f8')+W)
 final=np.fromfile(BASE/name/'final-shifted.f32',dtype='<f4').astype('f8').reshape(f.shape);dist=final+W;rho=dist.sum(axis=-1);v=(dist@C)/rho[...,None]*(rep['spacing_m']/rep['timestep_s']);density=RHO*rho
 assert np.all(np.isfinite(final)) and np.all(np.isfinite(v)) and np.all(np.isfinite(rho)) and np.all(rho>0)
 savedrho=np.fromfile(BASE/name/'density.f64',dtype='<f8').reshape(rho.shape);savedv=np.fromfile(BASE/name/'velocity.f64',dtype='<f8').reshape(v.shape)
 error=max(float(np.max(np.abs(savedrho-density))),float(np.max(np.abs(savedv-v))));assert error<1e-9
 initial_mass=float(np.sum(g.astype('f8')+W));final_mass=float(np.sum(dist));assert abs(initial_mass-rep['initial_mass_lattice'])<1e-6 and abs(final_mass-rep['final_mass_lattice'])<1e-6
 vref,pref=exact(n,.05);factor=(rep['spacing_m']/rep['timestep_s'])**2/3;p=factor*(density-density.mean());normv=np.linalg.norm(vref);normp=np.linalg.norm(pref)
 rf=f'original-beltrami-{n}-{s}-f64';rp=REF/rf
 for file in ('density.f64','velocity.f64'):assert sha(rp/file)==refrows[rf]['output_sha256'][file]
 rd=np.fromfile(rp/'density.f64',dtype='<f8').reshape(rho.shape);rv=np.fromfile(rp/'velocity.f64',dtype='<f8').reshape(v.shape);rpressure=factor*(rd-rd.mean())
 bname=f'original-beltrami-{n}-{s}-{rep["backend"]}';bp=REF/bname
 assert sha(bp/'shifted.f32')==refrows[bname]['output_sha256']['shifted.f32']
 archived=np.fromfile(bp/'shifted.f32',dtype='<f4').astype('f8').reshape(final.shape)
 outputs[name]={'velocity':v,'pressure':p,'reference_velocity':vref,'reference_pressure':pref}
 metrics[name]={'velocity_relative_l2':float(np.linalg.norm(v-vref)/normv),'pressure_relative_l2':float(np.linalg.norm(p-pref)/normp),'signed_relative_mass_drift':float(final_mass/initial_mass-1),'divergence':divergence(v),'maximum_mach':rep['maximum_mach'],'field_reconstruction_max_difference':error,'pressure_vs_archived_f64':float(np.linalg.norm(p-rpressure)/normp),'velocity_vs_archived_f64':float(np.linalg.norm(v-rv)/normv),'initial_sha256':row['initial_sha256']}
 baseline[name]={'max_shifted_population_difference':float(np.max(np.abs(final-archived))),'bitwise_equal':sha(BASE/name/'final-shifted.f32')==sha(bp/'shifted.f32')}
 resources[name]=row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['gpu_resource_passed'] and not row['rss_exceeded']
# Independently recompute one-step stream and ideal corrected collision.
one_errors={};initial=OLD/'beltrami-16-91-cpu/initial.f32';f=np.fromfile(initial,dtype='<f4').reshape(16,16,16,19).astype('f8');stream=np.empty_like(f)
for q,(cx,cy,cz) in enumerate(C):stream[...,q]=np.roll(f[...,q]-W[q],(int(cz),int(cy),int(cx)),axis=(0,1,2))
delta=stream.sum(-1)+W.sum()-1.;rho=1+delta;u=(stream@C)/rho[...,None];cu=u@C.T;speed=(u*u).sum(-1);omega=float(np.float32(1/(.5+3*NU*(.05/91)/(.004/16)**2)))
eq=W*(delta[...,None]+rho[...,None]*(3*cu+4.5*cu*cu-1.5*speed[...,None]));uncorrected=stream-omega*(stream-eq)
for name,row in run['one_step'].items():
 assert row['status']=='completed' and row['gpu_resource_passed'] and row['peak_rss_kib']<=2*1024*1024
 for f,h in row['output_sha256'].items():assert sha(BASE/name/f)==h
 expected=uncorrected.copy()
 if row['report']['mode']=='corrected':expected[...,0]-=(uncorrected-stream).sum(-1)
 actual=np.fromfile(BASE/name/'final-shifted.f32',dtype='<f4').reshape(expected.shape);one_errors[name]=float(np.max(np.abs(actual-expected)));assert one_errors[name]<=2e-7

def key(n,s,mode,backend):return f'case-n{n}-s{s}-{mode}-{backend}'
gates={};parity={};timecheck={};improvement={}
for mode in ['legacy','corrected']:
 for backend in ['cpu','vulkan']:
  seq=[metrics[key(n,s,mode,backend)] for n,s in [(8,23),(16,91),(32,363)]];ve=[x['velocity_relative_l2'] for x in seq];pe=[x['pressure_relative_l2'] for x in seq]
  gates[f'{mode}_{backend}_finite_mass_mach'] = all(metrics[key(n,s,mode,backend)]['maximum_mach']<=.15 and abs(metrics[key(n,s,mode,backend)]['signed_relative_mass_drift'])<=.002 for n,s in cases)
  gates[f'{mode}_{backend}_fine_accuracy']=ve[-1]<=.05 and pe[-1]<=.20 and seq[-1]['divergence']<=.05
  gates[f'{mode}_{backend}_velocity_refinement']=ve[0]>ve[1]>ve[2] and ve[0]/ve[1]>=1.25 and ve[1]/ve[2]>=1.25
  gates[f'{mode}_{backend}_pressure_refinement']=pe[0]>pe[1]>pe[2]
  a=outputs[key(16,91,mode,backend)];b=outputs[key(16,182,mode,backend)];c=outputs[key(16,364,mode,backend)];den=np.linalg.norm(a['reference_velocity']);pd=np.linalg.norm(a['reference_pressure'])
  d1=float(np.linalg.norm(a['velocity']-b['velocity'])/den);d2=float(np.linalg.norm(b['velocity']-c['velocity'])/den)
  timecheck[f'{mode}_{backend}']={'velocity_nominal_to_2x':d1,'velocity_2x_to_4x':d2,'pressure_nominal_to_2x':float(np.linalg.norm(a['pressure']-b['pressure'])/pd),'pressure_2x_to_4x':float(np.linalg.norm(b['pressure']-c['pressure'])/pd)}
  gates[f'{mode}_{backend}_velocity_time_sensitivity']=d2<=.02 and d2<=d1
  gates[f'{mode}_{backend}_f64_comparison']=all(metrics[key(n,s,mode,backend)]['velocity_vs_archived_f64']<=.005 and metrics[key(n,s,mode,backend)]['pressure_vs_archived_f64']<=.01 for n,s in cases)
for n,s in cases:
 for mode in ['legacy','corrected']:
  a=outputs[key(n,s,mode,'cpu')];b=outputs[key(n,s,mode,'vulkan')];den=np.linalg.norm(a['reference_velocity']);pd=np.linalg.norm(a['reference_pressure'])
  parity[f'n{n}s{s}_{mode}']={'velocity':float(np.linalg.norm(a['velocity']-b['velocity'])/den),'velocity_max_m_s':float(np.max(np.abs(a['velocity']-b['velocity']))),'pressure':float(np.linalg.norm(a['pressure']-b['pressure'])/pd)}
  p=parity[f'n{n}s{s}_{mode}'];gates[f'n{n}s{s}_{mode}_parity']=p['velocity']<=.005 and p['velocity_max_m_s']<=1e-4 and p['pressure']<=.005
for backend in ['cpu','vulkan']:
 legacy=abs(metrics[key(16,364,'legacy',backend)]['signed_relative_mass_drift']);corrected=abs(metrics[key(16,364,'corrected',backend)]['signed_relative_mass_drift'])
 improvement[backend]={'legacy':legacy,'corrected':corrected,'ratio':corrected/legacy if legacy else None}
 gates[f'{backend}_corrected_mass_reduction']=legacy>0 and corrected<=legacy/10 and all(abs(metrics[key(n,s,'corrected',backend)]['signed_relative_mass_drift'])<=1e-4 for n,s in cases)
gates['resources_all']=all(resources.values()) and run['campaign_seconds']<=1800 and sum(p.stat().st_size for p in BASE.rglob('*') if p.is_file())<=1024**3
gates['input_consistency']=all(metrics[key(n,s,'legacy','cpu')]['initial_sha256']==metrics[key(n,s,m,b)]['initial_sha256'] for n,s in cases for m in ['legacy','corrected'] for b in ['cpu','vulkan'])
result={'schema':'voxel-correction-beltrami-audit-v1','overall_passed':all(gates.values()),'gates':gates,'metrics':metrics,'parity':parity,'time_sensitivity':timecheck,'mass_improvement':improvement,'archived_centered_comparison':baseline,'one_step_max_abs':one_errors,'run_sha256':sha(BASE/'run.json'),'audit_sha256':sha(Path(__file__)),'wall_seconds':time.monotonic()-start,'scope':'Already-observed periodic synthetic Beltrami fields; no general flow, anatomy, held-out or clinical acceptance.'}
(OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n');shutil.copy2(Path(__file__),OUT/'audit_voxel_correction_beltrami.py')
print(json.dumps({'overall_passed':result['overall_passed'],'failed_gates':[k for k,v in gates.items() if not v],'mass_improvement':improvement,'original_pressure_errors':{f'{m}_{b}':[metrics[key(n,s,m,b)]['pressure_relative_l2'] for n,s in [(8,23),(16,91),(32,363)]] for m in ['legacy','corrected'] for b in ['cpu','vulkan']}},indent=2))
