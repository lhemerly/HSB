#!/usr/bin/env python3
"""Independent topology, first-step, ledger and physics audit of corrected replay."""
import json,resource,shutil,time
from pathlib import Path
import numpy as np
from audit_fractional_angle_holdout import geometric_reference,exact,flux,H,L,RHO,G,T
from audit_sparse_pressure_vulkan import W,field,f64_step,multi_ledger,topology
from run_pressure_rest_correction_replay import ROOT,DATA,OUT as RUN,ARCHIVES,sha
DEST=DATA/'pressure-rest-correction-replay-audit-v3'

def main():
 DEST.mkdir();start=time.monotonic();shutil.copyfile(Path(__file__),DEST/'audit-script.py');run=json.loads((RUN/'run.json').read_text());assert len(run['runs'])==12
 assert sha(RUN/'pressure_rest_correction_replay')==run['binary_sha256']
 for p,h in run['source_sha256'].items():
  assert sha(RUN/'sources'/p)==h
  if p!='scripts/audit_pressure_rest_correction_replay.py':assert sha(ROOT/p)==h
 archives={}
 for key,(name,audit) in ARCHIVES.items():
  base=DATA/name; ap=DATA/audit/'audit.json'; a=json.loads(ap.read_text()); rr=json.loads((base/'run.json').read_text())
  assert a['audit_integrity']=='passed' and a['status']=='failed' and a['run_sha256']==sha(base/'run.json')==run['archives'][key]['run_sha256'] and sha(ap)==run['archives'][key]['audit_sha256']
  archives[key]=(base,rr)
 assert sha(DATA/'pressure-ledger-transient-v2/results.json')==run['ledger_results_sha256']
 prior=DATA/'pressure-rest-correction-replay-audit-v2/audit.json';prior_result=json.loads(prior.read_text());assert prior_result['run_sha256']==sha(RUN/'run.json') and prior_result['audit_integrity']=='passed'
 results={}; states={};geometry_cache={}
 for name,row in run['runs'].items():
  assert row['exit_code']==0 and not row['timeout'] and not row['rss_exceeded'] and not row['vram_headroom_exceeded'] and row['peak_rss_kib']<=2*1024*1024 and row['wall_s']<=180
  if row['backend']=='vulkan':assert row['minimum_headroom_bytes']>=1024**3
  p=RUN/name;base,old_run=archives[row['source_archive']];old=base/row['source_case']
  for file,h in row['outputs'].items():assert sha(p/file)==h
  assert sha(RUN/(name+'.stdout'))==row['stdout_sha256'] and sha(RUN/(name+'.stderr'))==row['stderr_sha256']
  for file,h in old_run['runs'][row['source_case']]['outputs'].items():assert sha(old/file)==h
  r=json.loads((p/'report.json').read_text());prev=json.loads((old/'report.json').read_text());assert r['mode']=='rest_mass_correction' and r['backend']==row['backend'] and r['steps']==prev['steps']
  if row['backend']=='vulkan':assert r['identity']['backend']=='Vulkan' and r['full']['gpu']['allocated_buffer_bytes']<=128*1024**2
  geom=name.split('-')[0];orig=np.fromfile(old/'original.u8','u1');mask=np.fromfile(old/'mask.u8','u1');idx=np.fromfile(old/'indices.u32','<u4');sources=np.fromfile(old/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(old/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(old/'fractions.f64','<f8').reshape(-1,2)
  initial=np.fromfile(old/'initial.f32','<f4').reshape(-1,19);one=np.fromfile(p/'one.f32','<f4').reshape(-1,19);two=np.fromfile(p/'two.f32','<f4').reshape(-1,19);final=np.fromfile(p/'final.f32','<f4').reshape(-1,19)
  if geom not in geometry_cache:geometry_cache[geom]=geometric_reference(r)
  exorig,exmask,exnodes,reasons,ss,rr=geometry_cache[geom];assert np.array_equal(orig,exorig) and np.array_equal(mask,exmask) and np.array_equal(nodes,exnodes) and reasons==r['candidate_reasons'];topology(mask,idx,sources,np.array(r['dimensions']))
  cap=np.where(nodes[:,2]==1,0.,L);alpha=(cap-ss[nodes[:,1]])/(ss[nodes[:,0]]-ss[nodes[:,1]]);assert np.allclose(fractions[:,0],alpha,rtol=0,atol=1e-12) and np.allclose(fractions[:,1],np.maximum(alpha,.25),rtol=0,atol=1e-12)
  corrected=dict(r,mode='corrected');plain=f64_step(initial,sources,nodes,idx,r['ports'],r['pressure_pa'],corrected);inv={int(v):k for k,v in enumerate(idx)};inside=np.array([inv[int(x)] for x in nodes[:,1]]);adj=float(np.float32(W.sum()-1.))+plain[inside].sum(axis=1);scale=RHO*(r['spacing_m']/r['timestep_s'])**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];eff=fractions[:,1].astype('f4').astype('f8');adjusted=np.where(eff==1,target,adj+(target-adj)/eff);unique=nodes.copy();unique[:,2]=np.arange(1,len(nodes)+1);ref=f64_step(initial,sources,unique,idx,unique[:,2].tolist(),(adjusted*scale).tolist(),corrected);first=float(np.max(abs(one-ref)));assert first<=2e-7
  transfer,collision,residual=multi_ledger(one,two,sources,nodes,idx,r);event=r['two']['exchanges'][0];assert all(abs(x['outward_mass_kg']-y)<=1e-11 for x,y in zip(event['ports'],transfer)) and abs(event['collision_mass_change_kg']-collision)<=1e-11 and abs(residual)/r['two']['initial_interior_mass_kg']<=1e-8
  rho,vel=field(final,r);saved=np.fromfile(p/'fields.f64','<f8').reshape(-1,4);assert np.max(abs(saved-np.column_stack((rho,vel))))<=1e-9 and np.isfinite(final).all()
  selected=exorig[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);refv=exact(rr[idx][selected],T);axial=vel[selected,0]*r['cos']+vel[selected,1]*r['sin'];trans=-vel[selected,0]*r['sin']+vel[selected,1]*r['cos'];refp=G*(L/2-ss[idx][selected]);pressure=(rho[selected]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3
  oldfinal=np.fromfile(old/'final.f32','<f4').reshape(-1,19);oldrho,_=field(oldfinal,prev);oldp=(oldrho[selected]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3
  last=r['full']['exchanges'][-1];rates=[-last['ports'][0]['outward_mass_kg']/(RHO*r['timestep_s']*4*r['spacing_m']),last['ports'][1]['outward_mass_kg']/(RHO*r['timestep_s']*4*r['spacing_m'])]
  net=lambda q:sum(x['collision_mass_change_kg'] for x in q['full']['exchanges'])
  current=net(r);legacy=net(prev);ratio=abs(current)/abs(legacy) if legacy else None
  coeff=scale/(r['original_fluid_cells']*RHO*r['spacing_m']**3)
  net_port=lambda report:-sum(sum(p['outward_mass_kg'] for p in e['ports']) for e in report['full']['exchanges'])*coeff
  results[name]={'velocity_error':float(np.linalg.norm(axial-refv)/np.linalg.norm(refv)),'pressure_error':float(np.linalg.norm(pressure-refp)/np.linalg.norm(refp)), 'legacy_pressure_error':float(np.linalg.norm(oldp-refp)/np.linalg.norm(refp)), 'port_flow_errors':[float(abs(x-flux(T))/flux(T)) for x in rates], 'transverse_fraction':float(np.linalg.norm(trans)/np.linalg.norm(refv)), 'collision_mass_kg':current,'legacy_collision_mass_kg':legacy,'collision_ratio':ratio,'collision_gate':bool(ratio is not None and ratio<=.1),'net_port_contribution_pa':net_port(r),'legacy_net_port_contribution_pa':net_port(prev),'collision_contribution_pa':current*coeff,'legacy_collision_contribution_pa':legacy*coeff,'mach':r['full']['maximum_mach'],'relative_mass_residual':abs(r['full']['mass_balance_residual_kg'])/r['full']['initial_interior_mass_kg'],'one_step_f64_error':first}
  states[name]=(r,one,two,final,rho,vel,selected,refv)
 parity={};sensitivity={};improvement={}
 for geom in ('aligned','oblique'):
  for factor in (1,2,4):
   key=f'{geom}-{factor}x'; rc,oc,tc,fc,rhoc,vc,_,_=states[key+'-cpu'];rg,og,tg,fg,rhog,vg,_,_=states[key+'-vulkan']
   pop=max(float(np.max(abs(a.astype('f8')-b.astype('f8')))) for a,b in ((oc,og),(tc,tg),(fc,fg))); ve=float(np.max(abs(vc-vg)));pe=float(np.max(abs(rhoc-rhog))*(rc['spacing_m']/rc['timestep_s'])**2/3);ledger=0.
   for a,b in zip(rc['full']['exchanges'],rg['full']['exchanges']):ledger=max(ledger,abs(a['collision_mass_change_kg']-b['collision_mass_change_kg']),*(abs(x['outward_mass_kg']-y['outward_mass_kg']) for x,y in zip(a['ports'],b['ports'])))
   parity[key]={'population_max':pop,'velocity_max_m_s':ve,'pressure_max_pa':pe,'ledger_max_kg':ledger,'passed':bool(pop<=2e-7 and ve<=1e-4 and pe<=.001 and ledger<=1e-11)}
  for backend in ('cpu','vulkan'):
   a,b,c=[states[f'{geom}-{factor}x-{backend}'] for factor in (1,2,4)];selected=a[6]; norm=np.linalg.norm(a[7]);d12=float(np.linalg.norm((a[5]-b[5])[selected])/norm);d24=float(np.linalg.norm((b[5]-c[5])[selected])/norm);sensitivity[f'{geom}-{backend}']={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'passed':bool(d12<=.02 and d24<=.02 and d24<=d12)}
   e=results[f'{geom}-4x-{backend}']; improvement[f'{geom}-{backend}']={'corrected_pressure_error':e['pressure_error'],'legacy_pressure_error':e['legacy_pressure_error'],'passed':bool(e['pressure_error']<=.8*e['legacy_pressure_error'])}
 checks=all(x['collision_gate'] and x['mach']<=.15 and x['relative_mass_residual']<=1e-8 for x in results.values()) and all(x['passed'] for x in parity.values()) and all(x['passed'] for x in sensitivity.values()) and all(x['passed'] for x in improvement.values())
 assert all(results[k][f]==prior_result['results'][k][f] for k in results for f in ('velocity_error','pressure_error','legacy_pressure_error','collision_mass_kg','legacy_collision_mass_kg'))
 report={'status':'passed' if checks else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(DEST/'audit-script.py'),'prior_audit_sha256':sha(prior),'results':results,'parity':parity,'sensitivity':sensitivity,'improvement':improvement,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (DEST/'audit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':report['status'],'sensitivity':sensitivity,'improvement':improvement}))
if __name__=='__main__':main()
