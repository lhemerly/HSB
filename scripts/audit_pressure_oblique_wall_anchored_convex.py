#!/usr/bin/env python3
"""Independent full-3D wall-anchored stencil and step audit."""
import gzip,json,resource,sys,time
from pathlib import Path
import numpy as np
from audit_pressure_corner_wall_velocity_f64 import component_step
from audit_sparse_pressure_vulkan import field,multi_ledger
from audit_sparse_pressure_replay import C,W
from audit_fractional_angle_holdout import geometric_reference,exact,flux,L,RHO,G,T
from run_pressure_oblique_blend_diagnostic import ROOT,D,sha

def read(p,n):
 with gzip.open(p,'rb') as f:return np.frombuffer(f.read(),'<f8').reshape(-1,n)
def rebuild(idx,nodes,original,r,mode):
 nx,ny,_=r['dimensions'];plane=nx*ny;inv={int(x):i for i,x in enumerate(idx)};src=[];weights=[];records=[]
 for dense,_,_ in nodes:
  dense=int(dense);z=dense//plane; gx=dense%nx;gy=dense//nx%ny;target=-gx*r['sin']+gy*r['cos'];rows=[]
  for d in idx[(idx//plane)==z]:
   d=int(d)
   if not original[d]:continue
   x=d%nx;y=d//nx%ny;dist=(x-gx)**2+(y-gy)**2
   if dist<=9:
    t=-x*r['sin']+y*r['cos'];rows.append((d,t,dist))
  assert rows
  if mode=='wall':
   height=.004/r['spacing_m'];origin=-(.5-nx/2+r['phase_x_h'])*r['sin']+(.5-ny/2+r['phase_y_h'])*r['cos']+.5*height;lo_wall=-origin;hi_wall=height-origin
   full=[(d,t,1,dist,d) for d,t,dist in rows]+[(-1,lo_wall,0,0,-1),(-2,hi_wall,0,0,-2)]
   if target<=lo_wall:a=b=(-1,lo_wall,0,0,-1);f=0.
   elif target>=hi_wall:a=b=(-2,hi_wall,0,0,-2);f=0.
   else:
    choose=lambda xs:min(xs,key=lambda x:(abs(x[1]-target),x[2],x[3],x[4]))
    a=choose([x for x in full if x[1]<=target]);b=choose([x for x in full if x[1]>=target]);den=b[1]-a[1];f=0. if den==0 else (target-a[1])/den
  else:
   low=[x for x in rows if x[1]<=target];high=[x for x in rows if x[1]>=target]
   choose=lambda xs:min(xs,key=lambda x:(abs(x[1]-target),x[2],x[0]))
   if not low or not high:
    a=choose(low or high);b=a;f=0.
   else:
    a,b=choose(low),choose(high);den=b[1]-a[1];f=0. if den==0 else (target-a[1])/den
  assert 0<=f<=1
  src.append([inv[a[0]] if a[0]>=0 else -1,inv[b[0]] if b[0]>=0 else -1]);weights.append([1-f,f]);records.append({'ghost':dense,'neighbors':[a[0],b[0]],'weights':[1-f,f],'candidates':len(rows)})
 return np.array(src),np.array(weights),records

def independent(old,src,nodes,idx,frac,r,mode,select,weights):
 out=component_step(old,src,nodes,idx,frac,r,np.ones(len(nodes)))
 if mode=='baseline':return out
 inv={int(x):i for i,x in enumerate(idx)};offset=float(np.float32(W.sum()-1.));scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3;targets=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1]
 # Neighbors are original fluid; independently evaluate their post-collision velocity.
 for j,node in enumerate(nodes):
  interior=out[inv[int(node[1])]];d=offset+sum(float(v) for v in interior);u=np.array([sum(float(interior[q])*int(C[q,k]) for q in range(19))/(1+d) for k in range(3)]);ghost=d+(targets[j]-d)/frac[j];desired=np.zeros(3)
  for slot in range(2):
   if select[j,slot]<0:continue
   v=out[select[j,slot]];density=offset+sum(float(x) for x in v)
   for k in range(3):desired[k]+=weights[j,slot]*sum(float(v[q])*int(C[q,k]) for q in range(19))/(1+density)
  for q in range(19):
   ci=sum(u[k]*C[q,k] for k in range(3));cg=sum(desired[k]*C[q,k] for k in range(3));eqi=W[q]*(ghost+(1+ghost)*(3*ci+4.5*ci*ci-1.5*sum(u*u)));eqg=W[q]*(ghost+(1+ghost)*(3*cg+4.5*cg*cg-1.5*sum(desired*desired)));out[inv[int(node[0])],q]+=eqg-eqi
 return out

def main():
 root=Path(sys.argv[1]);start=time.monotonic();run=json.loads((root/'run.json').read_text());assert len(run['cases'])==12
 for f,h in run['source_sha256'].items():
  assert sha(root/'sources'/f)==h
  if f!='scripts/audit_pressure_oblique_wall_anchored_convex.py':assert sha(ROOT/f)==h
 oldroot=Path(sys.argv[2]);oldrun=json.loads((oldroot/'run.json').read_text());assert sha(oldroot/'run.json')=='6deb38c941529e2224515ae133890f853e936e3e3b7a147cbe63b6b2e1569af8'
 results={};states={}
 for key,meta in run['cases'].items():
  assert meta['exit_code']==0 and not meta['timeout'] and not meta['rss_exceeded'] and sha(root/(key+'.stdout'))==meta['stdout_sha256'] and sha(root/(key+'.stderr'))==meta['stderr_sha256'];source=ROOT/meta['source']
  for f,h in meta['input_hashes'].items():assert sha(source/f)==h
  r=json.loads((source/'report.json').read_text());idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);frac=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');original=np.fromfile(source/'original.u8','u1');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');case=root/key;rec=json.loads((case/'report.json').read_text());assert rec==json.loads((root/(key+'.stdout')).read_text())
  for f,h in rec['outputs'].items():assert sha(case/f)==h
  select,weight,records=rebuild(idx,nodes,original,r,rec['mode']);per=len(nodes)//4;assert len(rec['stencil'])==per
  for a,b in zip(records[:per],rec['stencil']):assert a['ghost']==b['ghost'] and a['neighbors']==b['neighbors'] and a['candidates']==b['candidates'] and max(abs(x-y) for x,y in zip(a['weights'],b['weights']))<1e-12
  for row in records:
   assert all(n in (-1,-2) or (original[n] and (n//(r['dimensions'][0]*r['dimensions'][1]))==row['ghost']//(r['dimensions'][0]*r['dimensions'][1])) for n in row['neighbors']) and min(row['weights'])>=0 and abs(sum(row['weights'])-1)<1e-12
  first=read(case/'first.f64.gz',19);before=read(case/'before.f64.gz',19);end=read(case/'terminal.f64.gz',19);ledger=read(case/'ledger.f64.gz',3);assert len(end)*4==len(initial) and len(ledger)==rec['steps_completed'];f3=np.tile(first,(4,1));b3=np.tile(before,(4,1));e3=np.tile(end,(4,1));firsterr=float(np.max(abs(independent(initial,src,nodes,idx,frac,r,rec['mode'],select,weight)-f3)));lasterr=float(np.max(abs(independent(b3,src,nodes,idx,frac,r,rec['mode'],select,weight)-e3)));assert max(firsterr,lasterr)<=1e-12
  transfer,collision,residual=multi_ledger(b3,e3,src,nodes,idx,r);ledgerr=max(float(np.max(abs(transfer-ledger[-1,:2]))),abs(collision-ledger[-1,2]));assert ledgerr<=1e-11 and abs(residual)/rec['initial_mass_kg']<=1e-8
  inv={int(d):i for i,d in enumerate(idx)};offset=float(np.float32(W.sum()-1));scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];ghost_diagnostics=[]
  for state in (f3,e3):
   ghost=state[[inv[int(n)] for n in nodes[:,0]]];adj=state[[inv[int(n)] for n in nodes[:,1]]];dg=offset+ghost.sum(axis=1);di=offset+adj.sum(axis=1);ug=(ghost@C)/(1+dg)[:,None];ui=(adj@C)/(1+di)[:,None];sample=state[np.maximum(select,0)];sv=(sample@C)/(1+offset+sample.sum(axis=2))[:,:,None];desired=(sv*weight[:,:,None]*(select>=0)[:,:,None]).sum(axis=1) if rec['mode'] in ('convex','wall') else ui;pressure_error=float(np.max(abs(dg-(di+(target-di)/frac)))*scale);velocity_error=float(np.max(abs(ug-desired)));assert pressure_error<=1e-4 and velocity_error<=1e-9;ghost_diagnostics.append({'pressure_error_pa':pressure_error,'velocity_error_lattice':velocity_error})
  mark=original[idx].astype(bool);massscale=r['density_kg_m3']*r['spacing_m']**3;m0=float(np.sum(initial[mark]+W)*massscale);mf=float(np.sum(e3[mark]+W)*massscale);mass=abs(mf-m0+float(ledger[:,:2].sum())-float(ledger[:,2].sum()))/m0;assert abs(mass-rec['mass_residual_relative'])<=1e-12
  archived=None
  if rec['mode'] in ('baseline','convex'):
   oldkey=key;prior=json.loads((oldroot/oldkey/'report.json').read_text());assert sha(oldroot/(oldkey+'.stdout'))==oldrun['cases'][oldkey]['stdout_sha256'] and prior==json.loads((oldroot/(oldkey+'.stdout')).read_text());p=oldroot/oldkey/'terminal.f64.gz';assert sha(p)==prior['outputs'][p.name];archived=float(np.max(abs(read(p,19)-end)));assert archived<=1e-12
  checks={'completed':rec['completed'],'finite_positive_terminal':bool(np.isfinite(end).all() and np.all(end+W>0)),'reported_peak_mach':bool(rec['peak_mach_including_terminal']<=.15),'mass':mass<=1e-8,'ghost':True};computed=None
  if rec['completed']:
   rho,velocity=field(e3,r);eo,_,_,_,ss,rr=geometric_reference(r);sel=eo[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);refv=exact(rr[idx][sel],T);norm=np.linalg.norm(refv);rp=G*(L/2-ss[idx][sel]);v=velocity[sel];ax=v[:,0]*r['cos']+v[:,1]*r['sin'];tr=-v[:,0]*r['sin']+v[:,1]*r['cos'];pressure=(rho[sel]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;den=RHO*r['timestep_s']*4*r['spacing_m'];flow=[-ledger[-1,0]/den,ledger[-1,1]/den];computed={'velocity_error':float(np.linalg.norm(ax-refv)/norm),'pressure_error':float(np.linalg.norm(pressure-rp)/np.linalg.norm(rp)),'transverse_fraction':float(np.linalg.norm(np.column_stack((tr,v[:,2])))/norm),'port_flow_error':[float(abs(x-flux(T))/flux(T)) for x in flow]};prior=rec['reference_errors'];assert all(abs(computed[k]-prior[k])<=1e-12 for k in ('velocity_error','pressure_error','transverse_fraction')) and np.max(abs(np.array(computed['port_flow_error'])-prior['port_flow_error']))<=1e-12;checks.update({'velocity':computed['velocity_error']<=.05,'pressure':computed['pressure_error']<=.1,'transverse':computed['transverse_fraction']<=.01,'port_flow':max(computed['port_flow_error'])<=.1});states[key]=(velocity,sel,norm)
  else:checks.update({'velocity':False,'pressure':False,'transverse':False,'port_flow':False})
  results[key]={'checks':checks,'passed':all(checks.values()),'completed':rec['completed'],'steps':rec['steps_completed'],'reason':rec['stopped_reason'],'metrics':computed,'first_step_error':firsterr,'terminal_step_error':lasterr,'terminal_ledger_error_kg':ledgerr,'mass_residual_relative':mass,'ghost_checks_first_terminal':ghost_diagnostics,'baseline_archive_error':archived,'stencil_count_plane':per,'single_neighbor':sum(x['weights'][1]==0 for x in records[:per]),'wall_anchored':sum(any(n<0 and w>0 for n,w in zip(x['neighbors'],x['weights'])) for x in records[:per]),'outside_clamped':sum(all(n<0 for n in x['neighbors']) for x in records[:per])}
 sensitivity={}
 for mode in ('baseline','convex','wall'):
  keys=[f'n16-{f}x-{mode}' for f in (1,2,4)]
  if not all(k in states for k in keys):sensitivity[mode]={'passed':False,'missing':True};continue
  a,b,c=[states[k] for k in keys];d12=float(np.linalg.norm((a[0]-b[0])[a[1]])/a[2]);d24=float(np.linalg.norm((b[0]-c[0])[a[1]])/a[2]);sensitivity[mode]={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'passed':bool(d12<=.02 and d24<=.02 and d24<=d12)}
 passed=bool(sensitivity['wall']['passed'] and all(results[f'n{n}-{f}x-wall']['passed'] for n,f in ((8,1),(16,1),(16,2),(16,4))))
 audit={'schema':'pressure-oblique-wall-anchored-convex-audit-v1','status':'passed' if passed else 'failed','audit_integrity':'passed','run_sha256':sha(root/'run.json'),'audit_script_sha256':sha(Path(__file__)),'results':results,'sensitivity':sensitivity,'candidate_gates_passed':passed,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False};(root/'audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps({'status':audit['status'],'sensitivity':sensitivity},indent=2))
if __name__=='__main__':main()
