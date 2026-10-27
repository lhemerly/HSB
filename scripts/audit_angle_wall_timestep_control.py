#!/usr/bin/env python3
"""Audit matched-angle periodic wall and timestep/relaxation control."""
import json,resource,time
import numpy as np
from audit_oblique_wall_isolation import analytical,flux,H,RHO,MU,G,T
from audit_sparse_voxel_vulkan import W,fields,f64_one
from audit_sparse_pressure_vulkan import topology
from run_angle_wall_timestep_control import ROOT,OUT as RUN,sha
DEST=ROOT/'data/direct-flow-validation/angle-wall-timestep-control-audit-v1'
def main():
 DEST.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());assert len(run['runs'])==12;prior=ROOT/'data/direct-flow-validation/fractional-angle-timestep-v1/run.json';pa=ROOT/'data/direct-flow-validation/fractional-angle-timestep-audit-v1/audit.json';old=json.loads(pa.read_text());assert old['status']=='failed' and old['audit_integrity']=='passed' and old['run_sha256']==sha(prior)==run['baseline_run_sha256'] and sha(pa)==run['baseline_audit_sha256']
 for p,h in run['source_sha256'].items():assert sha(RUN/'sources'/p)==sha(ROOT/p)==h
 assert sha(RUN/'angle_wall_timestep_control')==run['binary_sha256'];grid=np.linspace(0,H,10001);steady=analytical(grid,10000);assert np.max(abs(analytical(grid,0)))<=1e-7*np.max(steady) and abs(float(np.trapezoid(analytical(grid,T),grid))-flux(T))/flux(T)<=1e-7
 results={};states={};failed={}
 for name,row in run['runs'].items():
  assert sha(RUN/(name+'.stdout'))==row['stdout_sha256'] and sha(RUN/(name+'.stderr'))==row['stderr_sha256']
  for p,h in row['outputs'].items():assert sha(RUN/name/p)==h
  if row['exit_code']!=0 or row['timeout'] or row['rss_exceeded'] or row['vram_headroom_exceeded']:
   failed[name]={'exit_code':row['exit_code'],'stderr':(RUN/(name+'.stderr')).read_text()[:2000]};continue
  assert row['peak_rss_kib']<=2*1024*1024 and row['wall_seconds']<=180
  if row['backend']=='vulkan':assert row['vram_samples']>0 and row['minimum_headroom_bytes']>=1024**3
  p=RUN/name;r=json.loads((p/'report.json').read_text());n=r['n'];factor=r['time_factor'];d=r['dimensions'];h=r['spacing_m'];dt=r['timestep_s'];aligned=r['orientation']=='aligned';c=1. if aligned else 3/np.sqrt(13);s=0. if aligned else 2/np.sqrt(13);assert r['backend']==row['backend'] and n==16 and factor in (1,2,4) and d==[3*n,2*n,4] and h==H/n and r['steps']==363*factor and dt==T/r['steps'] and r['density_kg_m3']==RHO and r['dynamic_viscosity_pa_s']==MU and r['acceleration_x_m_s2']==G/(RHO*c) and r['cos']==c and r['sin']==s and r['mode']=='legacy' and r['phase_x_h']==.17 and r['phase_y_h']==-.23
  mask=np.fromfile(p/'mask.u8','u1');idx=np.fromfile(p/'indices.u32','<u4');sources=np.fromfile(p/'sources.u32','<u4').reshape(-1,19);initial=np.fromfile(p/'initial.f32','<f4').reshape(-1,19);one=np.fromfile(p/'one.f32','<f4').reshape(-1,19);final=np.fromfile(p/'final.f32','<f4').reshape(-1,19);xyz=np.arange(np.prod(d));x=xyz%d[0];y=xyz//d[0]%d[1];rcoord=(y+.5-.23)*h if aligned else ((3*(y+.5-.23)-2*(x+.5+.17))%(6*n))*h/np.sqrt(13);expected=(rcoord>0)&(rcoord<H);assert np.array_equal(mask,expected) and np.array_equal(idx,np.flatnonzero(expected));topology(mask,idx,sources,np.array(d));scale=RHO*(h/dt)**2/3;pref=-G*(s/c)*(rcoord[idx]-H/2);delta=(pref/scale).astype('f4');assert np.max(abs(initial-delta[:,None]*W.astype('f4')))<=1e-10;ref=f64_one(initial,sources,r);oneerr=float(np.max(abs(one-ref)));assert oneerr<=2e-7 and np.isfinite(final).all();f=fields(final,r);saved=np.fromfile(p/'fields.f64','<f8').reshape(-1,4);assert np.max(abs(f-saved))<=1e-9;mass0=float((initial.astype('f8')+W).sum());mass1=float((final.astype('f8')+W).sum());assert abs(mass0-r['full']['initial_mass'])<=1e-9*mass0 and abs(mass1-r['full']['final_mass'])<=1e-9*mass0
  axial=f[:,1]*c+f[:,2]*s;transverse=-f[:,1]*s+f[:,2]*c;target=analytical(rcoord[idx],T);norm=np.linalg.norm(target);error=float(np.linalg.norm(axial-target)/norm);cross=float(np.linalg.norm(transverse)/norm);flow=float(abs(H*np.mean(axial)-flux(T))/flux(T));pressure=(f[:,0]-RHO)*(h/dt)**2/3;pressure_err=float(np.max(abs((pressure-pressure.mean())-(pref-pref.mean()))));drift=abs(mass1/mass0-1);results[name]={'velocity_error':error,'flow_error':flow,'transverse_fraction':cross,'pressure_centered_max_error_pa':pressure_err,'mass_drift':drift,'maximum_mach':r['full']['maximum_mach'],'one_step_f64_max':oneerr,'fluid_cells':len(idx)};states[name]=(r,one,final,f,target,pref)
  if row['backend']=='vulkan':assert r['identity']['backend']=='Vulkan' and r['full']['gpu']['allocated_buffer_bytes']<=128*1024**2
 parity={}
 for orientation in ('aligned','oblique'):
  for factor in (1,2,4):
   a=f'{orientation}-16-{factor}x-cpu';b=f'{orientation}-16-{factor}x-vulkan';key=f'{orientation}-{factor}x'
   if a not in states or b not in states:parity[key]={'passed':False,'missing':True};continue
   rc,oc,fc,xc,_,_=states[a];rg,og,fg,xg,_,_=states[b];pop=max(float(np.max(abs(oc.astype('f8')-og.astype('f8')))),float(np.max(abs(fc.astype('f8')-fg.astype('f8')))));vel=float(np.max(abs(xc[:,1:]-xg[:,1:])));pressure=float(np.max(abs(xc[:,0]-xg[:,0]))*(rc['spacing_m']/rc['timestep_s'])**2/3);parity[key]={'population_max':pop,'velocity_max_m_s':vel,'pressure_max_pa':pressure,'passed':bool(pop<=2e-7 and vel<=1e-4 and pressure<=.001)}
 sensitivity={}
 for orientation in ('aligned','oblique'):
  for backend in ('cpu','vulkan'):
   keys=[f'{orientation}-16-{factor}x-{backend}' for factor in (1,2,4)];key=f'{orientation}-{backend}'
   if any(k not in states for k in keys):sensitivity[key]={'passed':False,'missing':True};continue
   rr=[states[k] for k in keys];r1,_,_,f1,target,pref=rr[0];r2,_,_,f2,_,_=rr[1];r4,_,_,f4,_,_=rr[2];norm=np.linalg.norm(target);d12=float(np.linalg.norm(f1[:,1:]-f2[:,1:])/norm);d24=float(np.linalg.norm(f2[:,1:]-f4[:,1:])/norm);pressure=lambda f,r:(f[:,0]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;center=lambda x:x-x.mean();p12=center(pressure(f1,r1)-pressure(f2,r2));p24=center(pressure(f2,r2)-pressure(f4,r4));pn=np.linalg.norm(center(pref));p12metric=float(np.linalg.norm(p12)/pn) if pn>0 else None;p24metric=float(np.linalg.norm(p24)/pn) if pn>0 else None;checks={'velocity_1x_2x':d12<=.02,'velocity_2x_4x':d24<=.02,'velocity_difference_nonincreasing':d24<=d12,'per_run_physics':all(results[k]['velocity_error']<=.05 and results[k]['flow_error']<=.05 and results[k]['transverse_fraction']<=.01 and results[k]['mass_drift']<=1e-4 and results[k]['maximum_mach']<=.15 for k in keys)};sensitivity[key]={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'mean_free_pressure_1x_2x':p12metric,'mean_free_pressure_2x_4x':p24metric,'mean_free_pressure_change_rms_pa':[float(np.sqrt(np.mean(p12*p12))),float(np.sqrt(np.mean(p24*p24)))],'checks':checks,'passed':all(checks.values())}
 elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;size=sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file());assert elapsed<=180 and rss<=2*1024*1024 and size<=1024**3 and elapsed+run['campaign_seconds']<=1800;passed=not failed and all(x['passed'] for x in parity.values()) and all(x['passed'] for x in sensitivity.values());result={'status':'passed' if passed else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(__file__),'results':results,'fixed_grid_sensitivity':sensitivity,'cpu_vulkan_gates':parity,'failed_runs':failed,'wall_seconds':elapsed,'peak_rss_kib':rss,'output_bytes':size,'scope':'N=16 periodic body-force wall control; forcing, topology and end treatment differ from pressure channel; not anatomical validation.'};(DEST/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'status':result['status'],'sensitivity':sensitivity,'parity':parity,'failed_runs':failed},indent=2));return passed
if __name__=='__main__':raise SystemExit(0 if main() else 2)
