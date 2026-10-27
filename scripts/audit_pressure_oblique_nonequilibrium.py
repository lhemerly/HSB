#!/usr/bin/env python3
"""Independent full-3D audit and frozen accuracy gates for ghost stress sweep."""
import gzip,json,resource,sys,time
from pathlib import Path
import numpy as np
from audit_pressure_oblique_wall_velocity_f64 import ratios,physical_ghost_check
from audit_pressure_corner_wall_velocity_f64 import component_step
from audit_sparse_pressure_vulkan import field,multi_ledger
from audit_sparse_pressure_replay import C,W
from audit_fractional_angle_holdout import geometric_reference,exact,flux,L,RHO,G,T
from run_pressure_oblique_blend_diagnostic import ROOT,D,sha

def read(p,n):
 with gzip.open(p,'rb') as f:return np.frombuffer(f.read(),'<f8').reshape(-1,n)
def independent(old,src,nodes,idx,frac,r,applied,beta,dist):
 new=component_step(old,src,nodes,idx,frac,r,applied);inverse={int(d):i for i,d in enumerate(idx)};offset=float(np.float32(W.sum()-1.))
 for j,distance in enumerate(dist):
  if distance is None:continue
  inner=new[inverse[int(nodes[j,1])]];dens=offset+sum(float(x) for x in inner);moment=np.zeros(3)
  for q in range(19):
   for axis in range(3):moment[axis]+=inner[q]*C[q,axis]
  u=moment/(1+dens);speed=sum(u*u);neq=np.empty(19)
  for q in range(19):
   cu=sum(u[k]*C[q,k] for k in range(3));equilibrium=W[q]*(dens+(1+dens)*(3*cu+4.5*cu*cu-1.5*speed));neq[q]=inner[q]-equilibrium
  new[inverse[int(nodes[j,0])]]+=(beta-1)*neq
 return new
def main():
 root=Path(sys.argv[1]);start=time.monotonic();run=json.loads((root/'run.json').read_text());assert len(run['cases'])==12
 for f,h in run['source_sha256'].items():
  assert sha(root/'sources'/f)==h
  if f!='scripts/audit_pressure_oblique_nonequilibrium.py':assert sha(ROOT/f)==h
 previous=json.loads((D/'pressure-oblique-wall-velocity-f64-v1/run.json').read_text());results={};states={}
 for key,meta in run['cases'].items():
  assert meta['exit_code']==0 and not meta['timeout'] and not meta['rss_exceeded'] and sha(root/(key+'.stdout'))==meta['stdout_sha256'] and sha(root/(key+'.stderr'))==meta['stderr_sha256'];source=ROOT/meta['source']
  for f,h in meta['input_hashes'].items():assert sha(source/f)==h
  r=json.loads((source/'report.json').read_text());idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);frac=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');case=root/key;rec=json.loads((case/'report.json').read_text());beta=rec['beta'];applied,ids,dist=ratios(nodes,r,'wall_velocity');assert len(ids)==4 and beta in (0,.5,1)
  for f,h in rec['outputs'].items():assert sha(case/f)==h
  first=read(case/'first.f64.gz',19);before=read(case/'before.f64.gz',19);end=read(case/'terminal.f64.gz',19);ledger=read(case/'ledger.f64.gz',3);assert len(end)*4==len(initial) and len(ledger)==rec['steps_completed'];first3=np.tile(first,(4,1));before3=np.tile(before,(4,1));end3=np.tile(end,(4,1));first_error=float(np.max(abs(independent(initial,src,nodes,idx,frac,r,applied,beta,dist)-first3)));last_error=float(np.max(abs(independent(before3,src,nodes,idx,frac,r,applied,beta,dist)-end3)));assert max(first_error,last_error)<=1e-12
  transfer,collision,residual=multi_ledger(before3,end3,src,nodes,idx,r);ledger_error=max(float(np.max(abs(transfer-ledger[-1,:2]))),abs(collision-ledger[-1,2]));assert ledger_error<=1e-11 and abs(residual)/rec['initial_mass_kg']<=1e-8
  firstghost=physical_ghost_check(first3,nodes,idx,frac,r,applied,dist);lastghost=physical_ghost_check(end3,nodes,idx,frac,r,applied,dist);offset=float(np.float32(W.sum()-1));u=(end@C)/(1+offset+end.sum(axis=1))[:,None];mach=float(np.linalg.norm(u,axis=1).max()*np.sqrt(3));assert abs(mach-rec['terminal_mach'])<=1e-12
  archived=None;n=r['n'];factor=rec['steps_requested']//({8:91,16:363}[n])
  if beta==1:
   if n==16 and factor in (2,4):
    assert rec['steps_completed']=={2:195,4:143}[factor] and rec['stopped_reason']=='mach';p=D/'pressure-oblique-local-growth-v1'/f'{factor}x'/'candidate-mach.f64.gz'
   else:
    oldkey=f'{n}-1x-wall_velocity';p=D/'pressure-oblique-wall-velocity-f64-v1'/oldkey/'final.f64.gz';assert sha(p)==previous['cases'][oldkey]['outputs'][p.name]
   archived=float(np.max(abs(read(p,19)-end3)));assert archived<=1e-12
  inverse={int(d):i for i,d in enumerate(idx)};mark=np.ones(len(idx),dtype=bool);mark[[inverse[int(v)] for v in nodes[:,0]]]=False;massscale=r['density_kg_m3']*r['spacing_m']**3
  original_mass=float(np.sum(initial[mark]+W)*massscale);final_mass=float(np.sum(end3[mark]+W)*massscale);independent_mass_residual=abs(final_mass-original_mass+float(ledger[:,:2].sum())-float(ledger[:,2].sum()))/original_mass;assert abs(original_mass-rec['initial_mass_kg'])<=1e-12 and abs(independent_mass_residual-rec['mass_residual_relative'])<=1e-12
  checks={'completed':rec['completed'],'finite_positive_until_stop':bool(np.isfinite(end).all() and np.all(end+W>0)),'mach_until_stop':bool(np.isfinite(mach) and mach<=.15),'mass':independent_mass_residual<=1e-8,'wall_pressure':firstghost['passed'] and lastghost['passed']};computed=None
  if rec['completed']:
   assert rec['steps_completed']==r['steps'] and np.all(end+W>0) and mach<=.15
   rho,velocity=field(end3,r);eo,_,_,_,ss,rr=geometric_reference(r);sel=eo[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);ref=exact(rr[idx][sel],T);norm=np.linalg.norm(ref);rp=G*(L/2-ss[idx][sel]);v=velocity[sel];ax=v[:,0]*r['cos']+v[:,1]*r['sin'];tr=-v[:,0]*r['sin']+v[:,1]*r['cos'];pressure=(rho[sel]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;den=RHO*r['timestep_s']*4*r['spacing_m'];flow=[-ledger[-1,0]/den,ledger[-1,1]/den];computed={'velocity_error':float(np.linalg.norm(ax-ref)/norm),'pressure_error':float(np.linalg.norm(pressure-rp)/np.linalg.norm(rp)),'transverse_fraction':float(np.linalg.norm(np.column_stack((tr,v[:,2])))/norm),'port_flow_error':[float(abs(x-flux(T))/flux(T)) for x in flow]};prior=rec['reference_errors'];assert all(abs(computed[k]-prior[k])<=1e-12 for k in ('velocity_error','pressure_error','transverse_fraction')) and np.max(abs(np.array(computed['port_flow_error'])-prior['port_flow_error']))<=1e-12
   checks.update({'velocity':computed['velocity_error']<=.05,'pressure':computed['pressure_error']<=.1,'transverse':computed['transverse_fraction']<=.01,'port_flow':max(computed['port_flow_error'])<=.1});states[key]=(velocity,sel,norm)
  else:checks.update({'velocity':False,'pressure':False,'transverse':False,'port_flow':False})
  results[key]={'checks':checks,'passed':all(checks.values()),'completed':rec['completed'],'steps':rec['steps_completed'],'reason':rec['stopped_reason'],'metrics':computed,'first_step_error':first_error,'terminal_step_error':last_error,'terminal_ledger_error_kg':ledger_error,'independent_mass_residual_relative':independent_mass_residual,'ghost_first':firstghost,'ghost_terminal':lastghost,'archived_endpoint_error':archived}
 sensitivities={}
 for beta in (0,50,100):
  keys=[f'n16-{f}x-b{beta:03d}' for f in (1,2,4)];name=f'b{beta:03d}'
  if not all(k in states for k in keys):sensitivities[name]={'passed':False,'missing':True};continue
  a,b,c=[states[k] for k in keys];d12=float(np.linalg.norm((a[0]-b[0])[a[1]])/a[2]);d24=float(np.linalg.norm((b[0]-c[0])[a[1]])/a[2]);sensitivities[name]={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'passed':bool(d12<=.02 and d24<=.02 and d24<=d12)}
 candidates={f'b{b:03d}':bool(sensitivities[f'b{b:03d}']['passed'] and all(results[f'n{n}-{f}x-b{b:03d}']['passed'] for n,f in ((8,1),(16,1),(16,2),(16,4)))) for b in (0,50,100)}
 audit={'schema':'pressure-oblique-nonequilibrium-audit-v1','status':'passed' if any(candidates.values()) else 'failed','audit_integrity':'passed','run_sha256':sha(root/'run.json'),'audit_script_sha256':sha(Path(__file__)),'results':results,'sensitivity':sensitivities,'oblique_candidate_gates':candidates,'n32':'no outside-wall ghosts; previous pressure failures remain','wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False};(root/'audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps({'status':audit['status'],'candidates':candidates,'sensitivity':sensitivities}))
if __name__=='__main__':main()
