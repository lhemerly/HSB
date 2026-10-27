#!/usr/bin/env python3
"""Reconstruct periodic channel geometry, forced collision and analytical gates."""
import json,resource,time
import numpy as np
from audit_sparse_voxel_vulkan import W,fields,f64_one
from audit_sparse_pressure_vulkan import topology
from run_oblique_wall_isolation import ROOT,OUT as RUN,sha
DEST=ROOT/'data/direct-flow-validation/oblique-wall-isolation-audit-v1';H=.004;RHO=1060.;MU=.004;G=100.;T=.2
def analytical(r,t):
 k=np.arange(1,4000,2,dtype=float);return G*r*(H-r)/(2*MU)-4*G*H**2/(MU*np.pi**3)*(np.sin(np.outer(r/H,k)*np.pi)*(np.exp(-(MU/RHO)*(k*np.pi/H)**2*t)/k**3)).sum(axis=1)
def flux(t):
 k=np.arange(1,4000,2,dtype=float);return float(G*H**3/(12*MU)-8*G*H**3/(MU*np.pi**4)*np.sum(np.exp(-(MU/RHO)*(k*np.pi/H)**2*t)/k**4))
def main():
 DEST.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());assert len(run['runs'])==12
 prior=ROOT/'data/direct-flow-validation/oblique-pressure-channel-v1/run.json';pa=ROOT/'data/direct-flow-validation/oblique-pressure-channel-audit-v3/audit.json';baseline=json.loads(pa.read_text());assert baseline['status']=='failed' and baseline['audit_integrity']=='passed' and baseline['run_sha256']==sha(prior)==run['baseline_run_sha256'] and run['baseline_audit_sha256']==sha(pa)
 for p,h in run['source_sha256'].items():assert sha(RUN/'sources'/p)==sha(ROOT/p)==h
 assert sha(RUN/'oblique_wall_isolation')==run['binary_sha256'];grid=np.linspace(0,H,10001);u0=analytical(grid,0);steady=analytical(grid,10000);assert np.max(abs(u0))<=1e-7*np.max(steady) and np.allclose(steady,G*grid*(H-grid)/(2*MU),rtol=1e-12,atol=1e-16) and abs(float(np.trapezoid(analytical(grid,T),grid))-flux(T))/flux(T)<=1e-7
 results={};states={};failed={}
 for name,row in run['runs'].items():
  assert sha(RUN/(name+'.stdout'))==row['stdout_sha256'] and sha(RUN/(name+'.stderr'))==row['stderr_sha256']
  for p,h in row['outputs'].items():assert sha(RUN/name/p)==h
  if row['exit_code']!=0 or row['timeout'] or row['rss_exceeded'] or row['vram_headroom_exceeded']:
   failed[name]={'exit_code':row['exit_code'],'stderr':(RUN/(name+'.stderr')).read_text()[:2000]};continue
  assert row['peak_rss_kib']<=2*1024*1024 and row['wall_seconds']<=180
  if row['backend']=='vulkan':assert row['vram_samples']>0 and row['minimum_headroom_bytes']>=1024**3
  p=RUN/name;r=json.loads((p/'report.json').read_text());n=r['n'];d=r['dimensions'];h=r['spacing_m'];dt=r['timestep_s'];aligned=r['orientation']=='aligned'; c=1. if aligned else 2/np.sqrt(5);s=0. if aligned else 1/np.sqrt(5);assert r['backend']==row['backend'] and n in (8,16,32) and d==[4*n,2*n,4] and h==H/n and r['steps']=={8:91,16:363,32:1450}[n] and dt==T/r['steps'] and r['density_kg_m3']==RHO and r['dynamic_viscosity_pa_s']==MU and r['acceleration_x_m_s2']==G/(RHO*c) and r['cos']==c and r['sin']==s and r['mode']=='legacy'
  mask=np.fromfile(p/'mask.u8','u1');idx=np.fromfile(p/'indices.u32','<u4');sources=np.fromfile(p/'sources.u32','<u4').reshape(-1,19);initial=np.fromfile(p/'initial.f32','<f4').reshape(-1,19);one=np.fromfile(p/'one.f32','<f4').reshape(-1,19);final=np.fromfile(p/'final.f32','<f4').reshape(-1,19);xyz=np.arange(np.prod(d));x=xyz%d[0];y=xyz//d[0]%d[1];rcoord=(y+.5)*h if aligned else ((2*y-x+.5)%(4*n))*h/np.sqrt(5);expected=(rcoord>0)&(rcoord<H);assert np.array_equal(mask,expected) and np.array_equal(idx,np.flatnonzero(expected));topology(mask,idx,sources,np.array(d));scale=RHO*(h/dt)**2/3;p_ref=-G*(s/c)*(rcoord[idx]-H/2);delta=(p_ref/scale).astype('f4');seed=delta[:,None]*W.astype('f4');assert np.max(np.abs(initial-seed))<=1e-10
  ref=f64_one(initial,sources,r);oneerr=float(np.max(abs(one-ref)));assert oneerr<=2e-7 and np.isfinite(final).all();f=fields(final,r);saved=np.fromfile(p/'fields.f64','<f8').reshape(-1,4);assert np.max(abs(f-saved))<=1e-9;mass0=float((initial.astype('f8')+W).sum());mass1=float((final.astype('f8')+W).sum());assert abs(mass0-r['full']['initial_mass'])<=1e-9*mass0 and abs(mass1-r['full']['final_mass'])<=1e-9*mass0
  axial=f[:,1]*c+f[:,2]*s;transverse=-f[:,1]*s+f[:,2]*c;target=analytical(rcoord[idx],T);norm=np.linalg.norm(target);err=float(np.linalg.norm(axial-target)/norm);cross=float(np.linalg.norm(transverse)/norm);flow=float(abs(H*np.mean(axial)-flux(T))/flux(T));pressure=(f[:,0]-RHO)*(h/dt)**2/3;error_pressure=float(np.max(abs((pressure-pressure.mean())-(p_ref-p_ref.mean()))));drift=abs(mass1/mass0-1);results[name]={'velocity_error':err,'flow_error':flow,'transverse_fraction':cross,'pressure_centered_max_error_pa':error_pressure,'mass_drift':drift,'maximum_mach':r['full']['maximum_mach'],'one_step_f64_max':oneerr,'fluid_cells':len(idx)};states[name]=(r,initial,one,final,f)
  if row['backend']=='vulkan':assert r['identity']['backend']=='Vulkan' and r['full']['gpu']['allocated_buffer_bytes']<=128*1024**2
 parity={}
 for ori in ('aligned','oblique'):
  for n in (8,16,32):
   ca=f'{ori}-{n}-cpu';ga=f'{ori}-{n}-vulkan'
   if ca not in states or ga not in states:parity[f'{ori}-{n}']={'passed':False,'missing':True};continue
   rc,*ac=states[ca];rg,*ag=states[ga];assert np.array_equal(ac[0],ag[0]);pop=float(np.max(abs(ac[2].astype('f8')-ag[2].astype('f8'))));vel=float(np.max(abs(ac[3][:,1:]-ag[3][:,1:])));pressure=float(np.max(abs(ac[3][:,0]-ag[3][:,0]))*(rc['spacing_m']/rc['timestep_s'])**2/3);parity[f'{ori}-{n}']={'population_max':pop,'velocity_max_m_s':vel,'pressure_max_pa':pressure,'passed':bool(pop<=2e-7 and vel<=1e-4 and pressure<=.001)}
 physics={}
 for ori in ('aligned','oblique'):
  for backend in ('cpu','vulkan'):
   keys=[f'{ori}-{n}-{backend}' for n in (8,16,32)]
   if any(k not in results for k in keys):physics[f'{ori}-{backend}']={'passed':False,'missing':True};continue
   coarse,mid,fine=[results[k] for k in keys];checks={'fine_velocity':bool(fine['velocity_error']<=.05),'fine_flow':bool(fine['flow_error']<=.05),'fine_transverse':bool(fine['transverse_fraction']<=.01),'velocity_refinement':bool(coarse['velocity_error']>mid['velocity_error']>fine['velocity_error'] and coarse['velocity_error']/mid['velocity_error']>=1.25 and mid['velocity_error']/fine['velocity_error']>=1.25),'mass_and_mach':bool(all(x['mass_drift']<=1e-4 and x['maximum_mach']<=.15 for x in (coarse,mid,fine)))};physics[f'{ori}-{backend}']={'checks':checks,'passed':all(checks.values())}
 elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;size=sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file());assert elapsed<=180 and rss<=2*1024*1024 and size<=1024**3 and elapsed+run['campaign_seconds']<=1800;passed=not failed and all(x['passed'] for x in parity.values()) and all(x['passed'] for x in physics.values());output={'status':'passed' if passed else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(__file__),'reference_flux_per_span_m2_s':flux(T),'results':results,'physics_gates':physics,'cpu_vulkan_gates':parity,'failed_runs':failed,'wall_seconds':elapsed,'peak_rss_kib':rss,'output_bytes':size,'scope':'Synthetic periodic body-force staircase-wall control; not the frozen pressure-port or anatomical problem.'};(DEST/'audit.json').write_text(json.dumps(output,indent=2)+'\n');print(json.dumps({'status':output['status'],'physics_gates':physics,'cpu_vulkan_gates':parity,'failed_runs':failed},indent=2));return passed
if __name__=='__main__':raise SystemExit(0 if main() else 2)
