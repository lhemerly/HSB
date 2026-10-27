#!/usr/bin/env python3
"""Independent matched periodic/solid-wall pressure-control audit."""
import json,resource,shutil,time
import numpy as np
from audit_sparse_pressure_vulkan import W,field,f64_step,multi_ledger,topology
from audit_fractional_angle_holdout import exact,flux
from run_pressure_matched_walls import ROOT,DATA,OUT as RUN,sha
DEST=DATA/'pressure-matched-walls-audit-v2'
def main():
 DEST.mkdir();start=time.monotonic();shutil.copyfile(ROOT/'scripts/audit_pressure_matched_walls.py',DEST/'audit-script.py');run=json.loads((RUN/'run.json').read_text());assert len(run['runs'])==12
 assert sha(RUN/'pressure_matched_walls')==run['binary_sha256']
 for file,h in run['source_sha256'].items():
  assert sha(RUN/'sources'/file)==h
  if file!='scripts/audit_pressure_matched_walls.py':assert sha(ROOT/file)==h
 prior=DATA/'pressure-periodic-plug-v1/run.json';ap=DATA/'pressure-periodic-plug-audit-v1/audit.json';a=json.loads(ap.read_text());assert a['status']=='passed' and a['audit_integrity']=='passed' and sha(prior)==a['run_sha256']==run['prior_run_sha256'] and sha(ap)==run['prior_audit_sha256']
 prior_base=prior.parent;prior_run=json.loads(prior.read_text());assert sha(prior_base/'pressure_periodic_plug')==prior_run['binary_sha256']
 for file,digest in prior_run['source_sha256'].items():assert sha(prior_base/'sources'/file)==digest
 for name,row in prior_run['runs'].items():
  for file,digest in row['outputs'].items():assert sha(prior_base/name/file)==digest
  assert sha(prior_base/(name+'.stdout'))==row['stdout_sha256'] and sha(prior_base/(name+'.stderr'))==row['stderr_sha256']
 earlier=DATA/'pressure-matched-walls-audit-v1/audit.json';earlier_data=json.loads(earlier.read_text());assert earlier_data['run_sha256']==sha(RUN/'run.json') and earlier_data['audit_integrity']=='passed'
 h=.00025;length=.016;rho0=1060.;gradient=100.;duration=.2;width=16*h;span=4*h;ref_u=gradient*duration/rho0
 # Linearized reference: zero temporal pressure derivative and spatial
 # velocity derivative; rho*du/dt + dp/dx = 0, with the declared cap values.
 assert abs(rho0*(gradient/rho0)-gradient)<1e-12 and gradient*length/2==.8
 grid=np.linspace(0,width,4001);wall_values=exact(grid,duration);assert np.max(abs(exact(grid,0)))<=1e-7*np.max(exact(grid,10000)) and abs(np.trapezoid(wall_values,grid)-flux(duration))/flux(duration)<=1e-6
 results={};states={};ref_cache={}
 for name,row in run['runs'].items():
  assert row['exit_code']==0 and not row['timeout'] and not row['rss_exceeded'] and not row['vram_headroom_exceeded'] and row['peak_rss_kib']<=2*1024*1024 and row['wall_s']<=180
  if row['backend']=='vulkan':assert row['minimum_headroom_bytes']>=1024**3
  p=RUN/name
  for file,digest in row['outputs'].items():assert sha(p/file)==digest
  assert sha(RUN/(name+'.stdout'))==row['stdout_sha256'] and sha(RUN/(name+'.stderr'))==row['stderr_sha256']
  r=json.loads((p/'report.json').read_text());geom=r['geometry'];assert geom in ('wall','periodic') and r['schema']=='pressure-matched-walls-v1' and r['mode']=='legacy' and r['backend']==row['backend'] and r['dimensions']==[66,18 if geom=='wall' else 16,4] and r['spacing_m']==h and r['density_kg_m3']==rho0 and r['gradient_pa_per_m']==gradient and r['length_m']==length and r['duration_s']==duration and r['steps']==363*r['factor'] and r['timestep_s']==duration/r['steps'] and r['ports']==[1,2] and r['pressure_pa']==[.8,-.8] and r['cap_fraction']==.5
  if row['backend']=='vulkan':assert r['identity']['backend']=='Vulkan' and r['full']['gpu']['allocated_buffer_bytes']<=128*1024**2
  mask=np.fromfile(p/'mask.u8','u1');idx=np.fromfile(p/'indices.u32','<u4');nodes=np.fromfile(p/'nodes.u32','<u4').reshape(-1,3);src=np.fromfile(p/'sources.u32','<u4').reshape(-1,19);initial=np.fromfile(p/'initial.f32','<f4').reshape(-1,19);one=np.fromfile(p/'one.f32','<f4').reshape(-1,19);two=np.fromfile(p/'two.f32','<f4').reshape(-1,19);final=np.fromfile(p/'final.f32','<f4').reshape(-1,19)
  ny=r['dimensions'][1];expected_mask=np.ones((4,ny,66),dtype='u1')
  if geom=='wall':expected_mask[:,[0,ny-1],:]=0
  assert np.array_equal(mask,expected_mask.ravel()) and len(idx)==r['fluid_cells']==66*16*4 and len(nodes)==r['node_count']==128 and r['original_fluid_cells']==64*16*4
  ys=range(1,17) if geom=='wall' else range(16)
  expected=np.array([((z*ny+y)*66+ghost,(z*ny+y)*66+adj,port) for z in range(4) for y in ys for ghost,adj,port in [(0,1,1),(65,64,2)]],dtype='u4');assert np.array_equal(nodes,expected);topology(mask,idx,src,np.array(r['dimensions']))
  x=(idx%66-.5)*h;scale=rho0*(h/r['timestep_s'])**2/3;delta=(gradient*(length/2-x)/scale).astype('f4');seed=delta[:,None]*W.astype('f4')[None,:];assert np.max(abs(initial-seed))<=1e-10
  plain=f64_step(initial,src,nodes,idx,r['ports'],r['pressure_pa'],r);inside=np.searchsorted(idx,nodes[:,1]);assert np.array_equal(idx[inside],nodes[:,1]);adj=float(np.float32(W.sum()-1.))+plain[inside].sum(axis=1);target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];adjusted=adj+(target-adj)/.5;unique=nodes.copy();unique[:,2]=np.arange(1,len(nodes)+1);ref=f64_step(initial,src,unique,idx,unique[:,2].tolist(),(adjusted*scale).tolist(),r);first=float(np.max(abs(one-ref)));assert first<=2e-7
  transfer,collision,residual=multi_ledger(one,two,src,nodes,idx,r);event=r['two']['exchanges'][0];assert all(abs(q['outward_mass_kg']-v)<=1e-11 for q,v in zip(event['ports'],transfer)) and abs(event['collision_mass_change_kg']-collision)<=1e-11 and abs(residual)/r['two']['initial_interior_mass_kg']<=1e-8
  rho,vel=field(final,r);saved=np.fromfile(p/'fields.f64','<f8').reshape(-1,4);assert np.max(abs(saved-np.column_stack((rho,vel))))<=1e-9 and np.isfinite(final).all()
  selected=(x>=length*.25)&(x<=length*.75);assert selected.sum()==32*16*4
  pressure=(rho[selected]-rho0)*(h/r['timestep_s'])**2/3;refp=gradient*(length/2-x[selected]);v=vel[selected]
  if geom not in ref_cache:
   y=((idx//66)%ny-.5)*h;ref_cache[geom]=exact(y[selected],duration) if geom=='wall' else np.full(int(selected.sum()),ref_u)
  reference=ref_cache[geom];unorm=np.linalg.norm(reference);ref_q=(flux(duration)*span if geom=='wall' else ref_u*width*span)
  last=r['full']['exchanges'][-1];rates=[-last['ports'][0]['outward_mass_kg']/(rho0*r['timestep_s']),last['ports'][1]['outward_mass_kg']/(rho0*r['timestep_s'])]
  velocity_error=float(np.linalg.norm(v[:,0]-reference)/unorm);pressure_error=float(np.linalg.norm(pressure-refp)/np.linalg.norm(refp));transverse=float(np.linalg.norm(v[:,1:])/unorm);flow_errors=[float(abs(q-ref_q)/ref_q) for q in rates];mass=abs(r['full']['mass_balance_residual_kg'])/r['full']['initial_interior_mass_kg'];mach=r['full']['maximum_mach']
  checks={'velocity':velocity_error<=.05,'pressure':pressure_error<=.1,'transverse':transverse<=.01,'port_flow':max(flow_errors)<=.05,'mass':mass<=1e-8,'mach':mach<=.15}
  results[name]={'velocity_error':velocity_error,'pressure_error':pressure_error,'transverse_fraction':transverse,'port_flow_errors':flow_errors,'relative_mass_residual':mass,'maximum_mach':mach,'one_step_f64_error':first,'checks':checks,'passed':all(checks.values())};states[name]=(r,one,two,final,rho,vel,selected,unorm)
 parity={};sensitivity={}
 for geom in ('periodic','wall'):
  for factor in (1,2,4):
   rc,oc,tc,fc,rhoc,vc,_,_=states[f'{geom}-{factor}x-cpu'];rg,og,tg,fg,rhog,vg,_,_=states[f'{geom}-{factor}x-vulkan'];pop=max(float(np.max(abs(a.astype('f8')-b.astype('f8')))) for a,b in ((oc,og),(tc,tg),(fc,fg)));ve=float(np.max(abs(vc-vg)));pe=float(np.max(abs(rhoc-rhog))*(h/rc['timestep_s'])**2/3);ledger=0.
   for a,b in zip(rc['full']['exchanges'],rg['full']['exchanges']):ledger=max(ledger,abs(a['collision_mass_change_kg']-b['collision_mass_change_kg']),*(abs(x['outward_mass_kg']-y['outward_mass_kg']) for x,y in zip(a['ports'],b['ports'])))
   parity[f'{geom}-{factor}']={'population_max':pop,'velocity_max_m_s':ve,'pressure_max_pa':pe,'ledger_max_kg':ledger,'passed':bool(pop<=2e-7 and ve<=1e-4 and pe<=.001 and ledger<=1e-11)}
  for backend in ('cpu','vulkan'):
   a,b,c=[states[f'{geom}-{factor}x-{backend}'] for factor in (1,2,4)];selected=a[6];d12=float(np.linalg.norm((a[5]-b[5])[selected])/a[7]);d24=float(np.linalg.norm((b[5]-c[5])[selected])/a[7]);sensitivity[f'{geom}-{backend}']={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'passed':bool(d12<=.02 and d24<=.02 and d24<=d12)}
 passed=all(x['passed'] for x in results.values()) and all(x['passed'] for x in parity.values()) and all(x['passed'] for x in sensitivity.values())
 assert all(results[k][f]==earlier_data['results'][k][f] for k in results for f in ('velocity_error','pressure_error','port_flow_errors','one_step_f64_error'))
 report={'status':'passed' if passed else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(DEST/'audit-script.py'),'earlier_audit_sha256':sha(earlier),'linear_reference_velocity_m_s':ref_u,'periodic_reference_flux_m3_s':ref_u*width*span,'wall_reference_flux_m3_s':float(flux(duration)*span),'results':results,'parity':parity,'sensitivity':sensitivity,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (DEST/'audit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':report['status'],'sensitivity':sensitivity,'results':results}))
if __name__=='__main__':main()
