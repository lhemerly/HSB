#!/usr/bin/env python3
"""Independent fixed-grid timestep/relaxation audit against frozen holdout."""
import json,resource,time
import numpy as np
from audit_fractional_angle_holdout import geometric_reference,exact,flux,H,L,RHO,MU,G,T
from audit_sparse_pressure_vulkan import W,field,f64_step,multi_ledger,topology
from run_fractional_bound_sensitivity import ROOT,OUT as RUN,sha
DEST=ROOT/'data/direct-flow-validation/fractional-bound-sensitivity-audit-v1'
def main():
 DEST.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());assert len(run['runs'])==12
 BASE=ROOT/'data/direct-flow-validation/fractional-angle-holdout-v1';prev=json.loads((BASE/'run.json').read_text());ap=ROOT/'data/direct-flow-validation/fractional-angle-holdout-audit-v1/audit.json';audit=json.loads(ap.read_text());assert audit['status']=='failed' and audit['audit_integrity']=='passed' and audit['run_sha256']==sha(BASE/'run.json')==run['baseline_run_sha256'] and sha(ap)==run['baseline_audit_sha256'];TIMED=ROOT/'data/direct-flow-validation/fractional-angle-timestep-v1';tr=json.loads((TIMED/'run.json').read_text());tap=ROOT/'data/direct-flow-validation/fractional-angle-timestep-audit-v1/audit.json';ta=json.loads(tap.read_text());assert ta['status']=='failed' and ta['audit_integrity']=='passed' and ta['run_sha256']==sha(TIMED/'run.json')==run['timestep_run_sha256'] and sha(tap)==run['timestep_audit_sha256']
 for path,archive in ((BASE,prev),(TIMED,tr)):
  for name,row in archive['runs'].items():
   for p,h in row['outputs'].items():assert sha(path/name/p)==h
 for p,h in run['source_sha256'].items():assert sha(RUN/'sources'/p)==sha(ROOT/p)==h
 assert sha(RUN/'fractional_bound_sensitivity')==run['binary_sha256'];grid=np.linspace(0,H,10001);steady=exact(grid,10000);assert np.max(abs(exact(grid,0)))<=1e-7*np.max(steady) and abs(np.trapezoid(exact(grid,T),grid)-flux(T))/flux(T)<=1e-7
 results={};states={};groups={16:geometric_reference(json.loads((BASE/"fractional-16-cpu/report.json").read_text()))};failed={}
 for name,row in run['runs'].items():
  for file,h in row['outputs'].items():assert sha(RUN/name/file)==h
  assert sha(RUN/(name+'.stdout'))==row['stdout_sha256'] and sha(RUN/(name+'.stderr'))==row['stderr_sha256']
  if row['exit_code']!=0 or row['timeout'] or row['rss_exceeded'] or row['vram_headroom_exceeded']:
   failed[name]={'exit_code':row['exit_code'],'stderr':(RUN/(name+'.stderr')).read_text()[:1500]};continue
  assert row['peak_rss_kib']<=2*1024*1024 and row['wall_seconds']<=180
  if row['backend']=='vulkan':assert row['vram_samples']>0 and row['minimum_headroom_bytes']>=1024**3
  p=RUN/name;r=json.loads((p/'report.json').read_text());n=r['n'];factor=r['time_factor'];policy=r['policy'];backend=r['backend'];assert n==16 and policy in ('uniform','floor50') and factor in (1,2,4) and backend==row['backend'] and r['orientation']=='holdout' and r['phase_x_h']==.17 and r['phase_y_h']==-.23 and r['steps']=={8:91,16:363,32:1450}[n]*factor and r['timestep_s']==T/r['steps'] and r['spacing_m']==H/n and r['density_kg_m3']==RHO and r['viscosity_pa_s']==MU and r['cos']==3/np.sqrt(13) and r['sin']==2/np.sqrt(13) and r['pressure_pa']==[G*L/2,-G*L/2] and r['ports']==[1,2]
  orig=np.fromfile(p/'original.u8','u1');mask=np.fromfile(p/'mask.u8','u1');idx=np.fromfile(p/'indices.u32','<u4');sources=np.fromfile(p/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(p/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(p/'fractions.f64','<f8').reshape(-1,2);initial=np.fromfile(p/'initial.f32','<f4').reshape(-1,19);one=np.fromfile(p/'one.f32','<f4').reshape(-1,19);two=np.fromfile(p/'two.f32','<f4').reshape(-1,19);final=np.fromfile(p/'final.f32','<f4').reshape(-1,19)
  if n not in groups:groups[n]=geometric_reference(r)
  exorig,exmask,exnodes,reasons,ss,rr=groups[n];assert np.array_equal(orig,exorig) and np.array_equal(mask,exmask) and np.array_equal(nodes,exnodes) and r['candidate_reasons']==reasons;topology(mask,idx,sources,np.array(r['dimensions']));oldpath=(BASE/f'fractional-16-{backend}') if factor==1 else (TIMED/f'fractional-16-{factor}x-{backend}')
  for file in ('original.u8','mask.u8','nodes.u32','indices.u32','sources.u32','initial.f32'):assert sha(p/file)==sha(oldpath/file)
  if policy=='uniform' and factor==1:
   uniform_old=BASE/f'uniform-16-{backend}'
   for file in ('original.u8','mask.u8','nodes.u32','fractions.f64','indices.u32','sources.u32','initial.f32','one.f32','two.f32','final.f32'):assert sha(p/file)==sha(uniform_old/file)
  cap=np.where(nodes[:,2]==1,0.,L);alpha=(cap-ss[nodes[:,1]])/(ss[nodes[:,0]]-ss[nodes[:,1]]);effective=np.maximum(alpha,.5) if policy=='floor50' else np.ones(len(alpha));assert np.all((alpha>0)&(alpha<=1)) and np.allclose(fractions[:,0],alpha,rtol=0,atol=1e-12) and np.allclose(fractions[:,1],effective,rtol=0,atol=1e-12) and r['clamped_nodes']==(int(np.count_nonzero(alpha<.5)) if policy=='floor50' else 0)
  scale=RHO*(r['spacing_m']/r['timestep_s'])**2/3;delta=(G*(L/2-ss[idx])/scale).astype('f4');seed=delta[:,None]*W.astype('f4')[None,:];assert np.max(abs(initial-seed))<=1e-10;rho0,u0=field(initial,r);assert np.max(abs(u0))<=1e-10 and np.max(abs((rho0-RHO)*(r['spacing_m']/r['timestep_s'])**2/3-G*(L/2-ss[idx])))<=1e-4
  plain=f64_step(initial,sources,nodes,idx,r['ports'],r['pressure_pa'],r);inv={int(v):k for k,v in enumerate(idx)};inside=np.array([inv[int(x)] for x in nodes[:,1]]);adj=float(np.float32(W.sum()-1.))+plain[inside].sum(axis=1);target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];eff=fractions[:,1].astype('f4').astype('f8');adjusted=np.where(eff==1,target,adj+(target-adj)/eff);unique=nodes.copy();unique[:,2]=np.arange(1,len(nodes)+1);ref=f64_step(initial,sources,unique,idx,unique[:,2].tolist(),(adjusted*scale).tolist(),r);one_error=float(np.max(abs(one-ref)));assert one_error<=2e-7
  transfer,collision,residual=multi_ledger(one,two,sources,nodes,idx,r);event=r['two']['exchanges'][0];mass=r['two']['initial_interior_mass_kg'];assert [x['port_id'] for x in event['ports']]==r['ports'] and all(abs(x['outward_mass_kg']-y)<=1e-11 for x,y in zip(event['ports'],transfer)) and abs(event['collision_mass_change_kg']-collision)<=1e-11 and abs(residual)/mass<=1e-8
  rho,vel=field(final,r);saved=np.fromfile(p/'fields.f64','<f8').reshape(-1,4);assert np.max(abs(saved-np.column_stack((rho,vel))))<=1e-9 and np.isfinite(final).all();selected=exorig[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);refv=exact(rr[idx][selected],T);v=vel[selected];axial=v[:,0]*r['cos']+v[:,1]*r['sin'];cross=-v[:,0]*r['sin']+v[:,1]*r['cos'];refp=G*(L/2-ss[idx][selected]);pfield=(rho[selected]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;norm=np.linalg.norm(refv);last=r['full']['exchanges'][-1];rates=[-last['ports'][0]['outward_mass_kg']/(RHO*r['timestep_s']*4*r['spacing_m']),last['ports'][1]['outward_mass_kg']/(RHO*r['timestep_s']*4*r['spacing_m'])];result={'velocity_error':float(np.linalg.norm(axial-refv)/norm),'pressure_error':float(np.linalg.norm(pfield-refp)/np.linalg.norm(refp)),'transverse_fraction':float(np.linalg.norm(cross)/norm),'port_flow_errors':[float(abs(x-flux(T))/flux(T)) for x in rates],'port_flux_per_span_m2_s':rates,'ledger_residual_fraction':abs(r['full']['mass_balance_residual_kg'])/r['full']['initial_interior_mass_kg'],'maximum_mach':r['full']['maximum_mach'],'one_step_f64_max':one_error,'clamped_nodes':r['clamped_nodes'],'node_count':len(nodes)};results[name]=result;states[name]=(r,one,two,final,vel,rho,selected,refv,refp)
  if backend=='vulkan':assert r['identity']['backend']=='Vulkan' and r['full']['gpu']['allocated_buffer_bytes']<=128*1024**2
 parity={}
 for policy,n in (('uniform',16),('floor50',16)):
  for factor in (1,2,4):
   ca=f'{policy}-{n}-{factor}x-cpu';ga=f'{policy}-{n}-{factor}x-vulkan';key=f'{policy}-{n}-{factor}x'
   if ca not in states or ga not in states:parity[key]={'passed':False,'missing':True};continue
   rc,*ac=states[ca];rg,*ag=states[ga];pop=max(float(np.max(abs(x.astype('f8')-y.astype('f8')))) for x,y in zip(ac[:3],ag[:3]));ve=float(np.max(abs(ac[3]-ag[3])));pe=float(np.max(abs(ac[4]-ag[4]))*(rc['spacing_m']/rc['timestep_s'])**2/3);ledger=0.
   for x,y in zip(rc['full']['exchanges'],rg['full']['exchanges']):ledger=max(ledger,abs(x['collision_mass_change_kg']-y['collision_mass_change_kg']),*(abs(a['outward_mass_kg']-b['outward_mass_kg']) for a,b in zip(x['ports'],y['ports'])))
   parity[key]={'population_max':pop,'velocity_max_m_s':ve,'pressure_max_pa':pe,'ledger_max_kg':ledger,'passed':bool(pop<=2e-7 and ve<=1e-4 and pe<=.001 and ledger<=1e-11)}
 sensitivity={}
 for policy in ('uniform','floor50','floor25'):
  for backend in ('cpu','vulkan'):
   fields=[];reports=[];selected=None;refv=None;refp=None
   for factor in (1,2,4):
    if policy=='floor25':
     path=(BASE/f'fractional-16-{backend}') if factor==1 else (TIMED/f'fractional-16-{factor}x-{backend}'); report=json.loads((path/'report.json').read_text());arr=np.fromfile(path/'fields.f64','<f8').reshape(-1,4)
     if selected is None:
      idx=np.fromfile(path/'indices.u32','<u4');exorig,_,_,_,ss,rr=groups[16];selected=exorig[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);refv=exact(rr[idx][selected],T);refp=G*(L/2-ss[idx][selected])
     fields.append(arr);reports.append(report)
    else:
     key=f'{policy}-16-{factor}x-{backend}'
     if key not in states:break
     r,_,_,_,v,rho,sel,rv,rp=states[key];fields.append(np.column_stack((rho,v)));reports.append(r);selected=sel;refv=rv;refp=rp
   if len(fields)!=3:sensitivity[f'{policy}-{backend}']={'passed':False,'missing':True};continue
   norm=np.linalg.norm(refv);d12=float(np.linalg.norm((fields[0][:,1:]-fields[1][:,1:])[selected])/norm);d24=float(np.linalg.norm((fields[1][:,1:]-fields[2][:,1:])[selected])/norm)
   def pressure(f,r):return (f[selected,0]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3
   p1,p2,p4=[pressure(f,r) for f,r in zip(fields,reports)];pn=np.linalg.norm(refp-refp.mean());center=lambda x:x-x.mean();p12=float(np.linalg.norm(center(p1-p2))/pn);p24=float(np.linalg.norm(center(p2-p4))/pn)
   def rates(r):
    last=r['full']['exchanges'][-1];return [-last['ports'][0]['outward_mass_kg']/(RHO*r['timestep_s']*4*r['spacing_m']),last['ports'][1]['outward_mass_kg']/(RHO*r['timestep_s']*4*r['spacing_m'])]
   q1,q2,q4=map(rates,reports);q12=max(abs(a-b)/float(flux(T)) for a,b in zip(q1,q2));q24=max(abs(a-b)/float(flux(T)) for a,b in zip(q2,q4));checks={'velocity_1x_2x':d12<=.02,'velocity_2x_4x':d24<=.02,'velocity_difference_nonincreasing':d24<=d12};sensitivity[f'{policy}-{backend}']={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'mean_free_pressure_1x_2x':p12,'mean_free_pressure_2x_4x':p24,'max_flow_change_1x_2x':q12,'max_flow_change_2x_4x':q24,'checks':checks,'passed':all(checks.values())}
 all_good=not failed and all(x['passed'] for x in parity.values()) and all(x['passed'] for x in sensitivity.values()) and all(x['ledger_residual_fraction']<=1e-8 and x['maximum_mach']<=.15 for x in results.values());elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;size=sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file());assert elapsed<=180 and rss<=2*1024*1024 and size<=1024**3 and elapsed+run['campaign_seconds']<=1800
 out={'status':'passed' if all_good else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(__file__),'results':results,'fixed_grid_sensitivity':sensitivity,'cpu_vulkan_gates':parity,'failed_runs':failed,'wall_seconds':elapsed,'peak_rss_kib':rss,'output_bytes':size,'scope':'N=16 pressure fraction and timestep/relaxation sensitivity on previously observed synthetic geometry; no anatomical or clinical validation.'};(DEST/'audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'status':out['status'],'sensitivity':sensitivity,'parity':parity,'failed_runs':failed},indent=2));return all_good
if __name__=='__main__':raise SystemExit(0 if main() else 2)
