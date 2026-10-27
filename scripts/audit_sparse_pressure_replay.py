#!/usr/bin/env python3
"""Independently reconstruct sampled compact pressure-node exchanges."""
import hashlib,json,resource,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT/'data/direct-flow-validation/pressure-channel-adapter-v2';RUN=ROOT/'data/direct-flow-validation/sparse-pressure-replay-v4';OUT=ROOT/'data/direct-flow-validation/sparse-pressure-replay-audit-v3'
resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
C=np.array([(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),(1,1,0),(-1,-1,0),(1,-1,0),(-1,1,0),(1,0,1),(-1,0,-1),(1,0,-1),(-1,0,1),(0,1,1),(0,-1,-1),(0,1,-1),(0,-1,1)],dtype=np.int32)
O=np.array([0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]);W=np.array([np.float32(1/3)]+[np.float32(1/18)]*6+[np.float32(1/36)]*12,dtype=np.float64)
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def sample(before,after,n,scale,mass_scale,delta):
 shape=(n,n,n,19);before=before.reshape(shape);after=after.reshape(shape);z,y,x=np.meshgrid(np.arange(n),np.arange(n),np.arange(1,n-1),indexing='ij');arr=before[z,y,x];out=after[z,y,x];g=np.empty_like(arr);left=0.;right=0.
 for q,(cx,cy,cz) in enumerate(C):
  sy=y-cy;valid=(sy>=0)&(sy<n);sz=(z-cz)%n;sx=x-cx
  pulled=before[sz,np.clip(sy,0,n-1),sx,q];g[...,q]=np.where(valid,pulled,arr[...,O[q]])
  inflow=(g[...,q].astype(np.float64)+W[q]);outflow=arr[...,q].astype(np.float64)+W[q]
  left+=float(np.sum(inflow[valid&(x==1)&(cx==1)]));right+=float(np.sum(inflow[valid&(x==n-2)&(cx==-1)]))
  dy=y+cy;forward=(dy>=0)&(dy<n);left-=float(np.sum(outflow[forward&(x==1)&(cx==-1)]));right-=float(np.sum(outflow[forward&(x==n-2)&(cx==1)]))
 collision=float(np.sum(out.astype(np.float64)-g.astype(np.float64),dtype=np.float64))*mass_scale
 before_mass=float(np.sum(arr.astype(np.float64)+W))*mass_scale;after_mass=float(np.sum(out.astype(np.float64)+W))*mass_scale
 inlet=-left*mass_scale;outlet=-right*mass_scale;residual=after_mass-before_mass+inlet+outlet-collision
 leftp=(np.sum(after[:,:,0,:].astype(np.float64)+W,axis=-1)-1.)*scale;rightp=(np.sum(after[:,:,-1,:].astype(np.float64)+W,axis=-1)-1.)*scale
 target=float(delta)*scale;pressure_error=float(max(np.max(abs(leftp-target)),np.max(abs(rightp+target))))
 return {'initial_interior_mass_kg':before_mass,'final_interior_mass_kg':after_mass,'inlet_outward_mass_kg':inlet,'outlet_outward_mass_kg':outlet,'collision_mass_change_kg':collision,'mass_balance_residual_kg':residual,'maximum_sampled_boundary_pressure_error_pa':pressure_error}
def main():
 OUT.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());prior=json.loads((BASE/'results.json').read_text());assert prior['passed'] and run['prior_results_sha256']==sha(BASE/'results.json')==sha(ROOT/'docs/evidence/pressure-channel-adapter.json')
 for p,h in run['source_sha256'].items():assert sha(RUN/'sources'/p)==sha(ROOT/p)==h
 assert sha(RUN/'sparse-pressure-replay')==run['binary_sha256'] and len(run['runs'])==4
 results={}
 for name,row in run['runs'].items():
  assert row['exit_code']==0 and not row['timeout'] and not row['rss_exceeded'] and row['peak_rss_kib']<=2*1024*1024 and row['wall_seconds']<=180 and row['final_exact']
  ref=BASE/name;dest=RUN/name
  for p,h in row['inputs'].items():assert sha(ref/p)==h
  for p,h in row['outputs'].items():assert sha(dest/p)==h
  actual=json.loads((dest/'report.json').read_text());arch=json.loads((ref/'report.json').read_text());n=actual['n'];steps=actual['steps'];mass=arch['initial_interior_mass_kg'];assert len(actual['exchanges'])==len(arch['exchanges'])==steps
  assert sha(dest/'final.f32')==sha(ref/'final.f32');max_prior=0.
  for a,b in zip(actual['exchanges'],arch['exchanges']):
   assert a['end_time_s']==b['end_time_s']
   for key in ('inlet_outward_mass_kg','outlet_outward_mass_kg','collision_mass_change_kg'):
    diff=abs(a[key]-b[key])/mass;max_prior=max(max_prior,diff);assert diff<=1e-12
   assert abs(a['mass_balance_residual_kg'])/a['initial_interior_mass_kg']<=1e-8
  targets=np.fromfile(ref/'pressure_schedule.f32',dtype='<f4');assert len(targets)==steps
  scale=actual['density_kg_m3']*(actual['spacing_m']/actual['timestep_s'])**2/3.;mass_scale=actual['density_kg_m3']*actual['spacing_m']**3;checks=[]
  for step in actual['selected_steps']:
   before=np.fromfile(dest/f'step-{step}-before.f32',dtype='<f4');after=np.fromfile(dest/f'step-{step}-after.f32',dtype='<f4');assert before.size==after.size==n**3*19 and np.isfinite(before).all() and np.isfinite(after).all()
   if step==0:assert np.array_equal(before,np.fromfile(ref/'initial.f32',dtype='<f4'))
   if step==steps-1:assert np.array_equal(after,np.fromfile(dest/'final.f32',dtype='<f4'))
   reconstructed=sample(before,after,n,scale,mass_scale,targets[step]);record=actual['exchanges'][step];errors={}
   for key in ('initial_interior_mass_kg','final_interior_mass_kg','inlet_outward_mass_kg','outlet_outward_mass_kg','collision_mass_change_kg','mass_balance_residual_kg'):
    errors[key]=abs(reconstructed[key]-record[key])/mass;assert errors[key]<=1e-12,(name,step,key,errors[key])
   assert abs(reconstructed['mass_balance_residual_kg'])/mass<=1e-12
   checks.append({'step':step,'max_normalized_difference':max(errors.values()),'boundary_pressure_error_pa':reconstructed['maximum_sampled_boundary_pressure_error_pa']})
  results[name]={'final_exact':True,'steps_checked':steps,'selected_independent_steps':checks,'maximum_archive_exchange_difference_over_initial_mass':max_prior,'maximum_relative_step_residual':actual['maximum_relative_step_residual']}
  print(json.dumps({'case':name,'steps':steps,'max_archive_fraction':max_prior,'sampled':checks}),flush=True)
 elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;size=sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file())+sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file());passed=elapsed<=180 and rss<=2*1024*1024 and size<=1024**3 and elapsed+run['campaign_seconds']<=1800
 result={'status':'passed' if passed else 'failed','run_sha256':sha(RUN/'run.json'),'script_sha256':sha(__file__),'cases':results,'wall_seconds':elapsed,'peak_rss_kib':rss,'output_bytes':size,'scope':'Replay of already observed aligned channel fields; sampled independent transfer and storage checks, no anatomical boundary validation.'}
 (OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n');return passed
if __name__=='__main__':raise SystemExit(0 if main() else 2)
