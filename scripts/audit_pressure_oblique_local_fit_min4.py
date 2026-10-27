#!/usr/bin/env python3
"""Independent 3D reconstruction and fixed gates for local ghost-velocity reconstruction."""
import gzip,json,resource,sys,time
from pathlib import Path
import numpy as np
from audit_pressure_oblique_wall_velocity_f64 import ratios
from audit_pressure_corner_wall_velocity_f64 import component_step
from audit_sparse_pressure_vulkan import field,multi_ledger
from audit_sparse_pressure_replay import C,W
from audit_fractional_angle_holdout import geometric_reference,exact,flux,L,H,RHO,G,T
from run_pressure_oblique_blend_diagnostic import ROOT,D,sha

def read(p,n):
 with gzip.open(p,'rb') as f:return np.frombuffer(f.read(),'<f8').reshape(-1,n)
def build(nodes,idx,original,r,mode,record):
 if mode=='baseline':assert not record;return None
 nx,ny,nz=r['dimensions'];h=r['spacing_m'];plane=nx*ny;inv={int(d):i for i,d in enumerate(idx)};items=[];count=len(record);assert len(nodes)==4*count
 def coords(d):
  x=(d%nx+.5-nx/2+r['phase_x_h']);y=(d//nx%ny+.5-ny/2+r['phase_y_h']);return x*r['cos']+y*r['sin'], -x*r['sin']+y*r['cos']+H/(2*h)
 for j,node in enumerate(nodes):
  ghost=int(node[0]);z=ghost//plane;sg,rg=coords(ghost);valid=[]
  for i,d in enumerate(idx):
   if d//plane!=z or original[d]==0:continue
   ss,rr=coords(int(d));ds=ss-sg;dr=rr-rg;dist=(int(d)%nx-ghost%nx)**2+(int(d)//nx%ny-ghost//nx%ny)**2
   if dist<=9:valid.append((float(dist),int(d),i,ds,dr,rr))
  valid=sorted(valid,key=lambda x:(x[0],x[1]))[:12];assert len(valid)>=4;usewall=mode=='wall' and (rg<=1 or rg>=H/h-1);wall=0. if rg<=H/(2*h) else H/h
  X=np.array([[v[5]-wall,v[3]*(v[5]-wall)] if usewall else [1.,v[3],v[4]] for v in valid]);weights=np.array([1/(1+v[0]) for v in valid]);Aw=X*np.sqrt(weights)[:,None];target=np.array([rg-wall,0.]) if usewall else np.array([1.,0.,0.]);pinv=np.linalg.lstsq(Aw,np.eye(len(valid)),rcond=None)[0];coef=(target@pinv)*np.sqrt(weights);rank=int(np.linalg.matrix_rank(Aw));cond=float(np.linalg.cond(Aw));assert rank==X.shape[1] and cond<=1e6 and np.max(abs(coef@X-target))<=1e-10
  saved=record[j%count];assert int(node[0])%plane==saved['ghost'] and [v[1]%plane for v in valid]==saved['neighbors'] and rank==saved['rank'] and abs(cond-saved['condition'])<=1e-10 and np.max(abs(coef-saved['coefficients']))<=1e-10 and ((saved['wall_coordinate_grid'] is None and not usewall) or (usewall and abs(wall-saved['wall_coordinate_grid'])<=1e-10));items.append(([v[2] for v in valid],coef))
 return items
def velocities(state,nodes,idx,items,mode):
 inverse={int(d):i for i,d in enumerate(idx)};offset=float(np.float32(W.sum()-1.));inside=state[[inverse[int(d)] for d in nodes[:,1]]];ui=(inside@C)/(1+offset+inside.sum(axis=1))[:,None]
 if mode=='baseline':return ui
 rho=1+offset+state.sum(axis=1);u=(state@C)/rho[:,None];return np.stack([coef@u[sel] for sel,coef in items])
def independent(old,src,nodes,idx,frac,r,mode,items):
 out=component_step(old,src,nodes,idx,frac,r,np.ones(len(nodes)))
 if mode=='baseline':return out
 inverse={int(d):i for i,d in enumerate(idx)};offset=float(np.float32(W.sum()-1.));scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3;targets=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];desired=velocities(out,nodes,idx,items,mode)
 for j,node in enumerate(nodes):
  inside=out[inverse[int(node[1])]];density=offset+sum(float(x) for x in inside);moment=np.zeros(3)
  for q in range(19):
   for axis in range(3):moment[axis]+=inside[q]*C[q,axis]
  u=moment/(1+density);ghost=density+(targets[j]-density)/frac[j];uv=desired[j]
  for q in range(19):
   ci=sum(u[k]*C[q,k] for k in range(3));cg=sum(uv[k]*C[q,k] for k in range(3));eqi=W[q]*(ghost+(1+ghost)*(3*ci+4.5*ci*ci-1.5*sum(u*u)));eqg=W[q]*(ghost+(1+ghost)*(3*cg+4.5*cg*cg-1.5*sum(uv*uv)));out[inverse[int(node[0])],q]+=eqg-eqi
 return out
def ghost_checks(state,nodes,idx,frac,r,mode,items,dist):
 inv={int(d):i for i,d in enumerate(idx)};offset=float(np.float32(W.sum()-1));ghost=state[[inv[int(v)] for v in nodes[:,0]]];inside=state[[inv[int(v)] for v in nodes[:,1]]];dg=offset+ghost.sum(axis=1);di=offset+inside.sum(axis=1);ug=(ghost@C)/(1+dg)[:,None];ui=(inside@C)/(1+di)[:,None];expected=velocities(state,nodes,idx,items,mode);scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];desired=di+(target-di)/frac;pressure=float(np.max(abs(dg-desired))*scale);velocity=float(np.max(abs(ug-expected)));wall=[]
 for j,d in enumerate(dist):
  if d is not None:
   weight=d[1]/(d[1]-d[0]);wall.append(float(np.linalg.norm((1-weight)*ui[j]+weight*ug[j])))
 return {'pressure_error_pa':pressure,'velocity_error_lattice':velocity,'wall_linear_interpolation_proxy_lattice':max(wall) if wall else None,'passed':pressure<=1e-4 and velocity<=1e-9}
def main():
 root=Path(sys.argv[1]);start=time.monotonic();run=json.loads((root/'run.json').read_text());assert len(run['cases'])==12
 for f,h in run['source_sha256'].items():
  assert sha(root/'sources'/f)==h
  if f!='scripts/audit_pressure_oblique_local_fit_min4.py':assert sha(ROOT/f)==h
 old16=json.loads((D/'fractional-angle-f64-v1/run.json').read_text());old8=json.loads((D/'pressure-oblique-wall-velocity-f64-v1/run.json').read_text());results={};states={}
 for key,meta in run['cases'].items():
  assert not meta['timeout'] and not meta['rss_exceeded'] and sha(root/(key+'.stdout'))==meta['stdout_sha256'] and sha(root/(key+'.stderr'))==meta['stderr_sha256'];source=ROOT/meta['source']
  for f,h in meta['input_hashes'].items():assert sha(source/f)==h
  if meta['exit_code']!=0:
   assert meta['exit_code']==1 and 'assert len(sel)>=4' in (root/(key+'.stderr')).read_text();r=json.loads((source/'report.json').read_text());nx,ny,_=r['dimensions'];idx=np.fromfile(source/'indices.u32','<u4');nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);original=np.fromfile(source/'original.u8','u1');valid=idx[(idx<nx*ny)&(original[idx]!=0)];bad=[]
   for d,_,_ in nodes[nodes[:,0]<nx*ny]:
    dx=(valid%nx).astype('i8')-int(d%nx);dy=(valid//nx).astype('i8')-int(d//nx);count=int(np.sum(dx*dx+dy*dy<=9));
    if count<4:bad.append({'ghost':int(d),'neighbors':count})
   assert bad;results[key]={'checks':{'stencil':False},'passed':False,'completed':False,'reason':'insufficient_stencil','rejected_nodes':bad};continue
  r=json.loads((source/'report.json').read_text());idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);frac=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');case=root/key;rec=json.loads((case/'report.json').read_text());mode=rec['mode'];_,ids,dist=ratios(nodes,r,'wall_velocity');assert len(ids)==4;original=np.fromfile(source/'original.u8','u1');items=build(nodes,idx,original,r,mode,rec['stencils'])
  for f,h in rec['outputs'].items():assert sha(case/f)==h
  first=read(case/'first.f64.gz',19);before=read(case/'before.f64.gz',19);end=read(case/'terminal.f64.gz',19);ledger=read(case/'ledger.f64.gz',3);assert len(end)*4==len(initial) and len(ledger)==rec['steps_completed'];f3=np.tile(first,(4,1));b3=np.tile(before,(4,1));e3=np.tile(end,(4,1));firsterr=float(np.max(abs(independent(initial,src,nodes,idx,frac,r,mode,items)-f3)));lasterr=float(np.max(abs(independent(b3,src,nodes,idx,frac,r,mode,items)-e3)));assert max(firsterr,lasterr)<=1e-12
  transfer,collision,residual=multi_ledger(b3,e3,src,nodes,idx,r);ledgerr=max(float(np.max(abs(transfer-ledger[-1,:2]))),abs(collision-ledger[-1,2]));assert ledgerr<=1e-11 and abs(residual)/rec['initial_mass_kg']<=1e-8
  firstghost=ghost_checks(f3,nodes,idx,frac,r,mode,items,dist);lastghost=ghost_checks(e3,nodes,idx,frac,r,mode,items,dist);offset=float(np.float32(W.sum()-1));u=(end@C)/(1+offset+end.sum(axis=1))[:,None];mach=float(np.linalg.norm(u,axis=1).max()*np.sqrt(3));assert abs(mach-rec['terminal_mach'])<=1e-12
  n=r['n'];factor=rec['steps_requested']//({8:91,16:363}[n]);archived=None
  if mode=='baseline':
   assert rec['completed']
   if n==8:
    name='8-1x-unchanged';p=D/'pressure-oblique-wall-velocity-f64-v1'/name/'final.f64.gz';assert sha(p)==old8['cases'][name]['outputs'][p.name];arch=read(p,19)
   else:
    name=f'{factor}x';p=D/'fractional-angle-f64-v1'/name/'final.f64';assert sha(p)==old16['cases'][name]['outputs'][p.name];arch=np.fromfile(p,'<f8').reshape(-1,19)
   archived=float(np.max(abs(arch-e3)));assert archived<=1e-12
  inv={int(d):i for i,d in enumerate(idx)};mark=np.ones(len(idx),dtype=bool);mark[[inv[int(v)] for v in nodes[:,0]]]=False;massscale=r['density_kg_m3']*r['spacing_m']**3;m0=float(np.sum(initial[mark]+W)*massscale);mf=float(np.sum(e3[mark]+W)*massscale);mass=abs(mf-m0+float(ledger[:,:2].sum())-float(ledger[:,2].sum()))/m0;assert abs(mass-rec['mass_residual_relative'])<=1e-12
  checks={'completed':rec['completed'],'finite_positive_until_stop':bool(np.isfinite(end).all() and np.all(end+W>0)),'mach_until_stop':bool(np.isfinite(mach) and mach<=.15),'mass':mass<=1e-8,'ghost':firstghost['passed'] and lastghost['passed']};computed=None
  if rec['completed']:
   rho,velocity=field(e3,r);eo,_,_,_,ss,rr=geometric_reference(r);sel=eo[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);refv=exact(rr[idx][sel],T);norm=np.linalg.norm(refv);rp=G*(L/2-ss[idx][sel]);v=velocity[sel];ax=v[:,0]*r['cos']+v[:,1]*r['sin'];tr=-v[:,0]*r['sin']+v[:,1]*r['cos'];pressure=(rho[sel]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;den=RHO*r['timestep_s']*4*r['spacing_m'];flow=[-ledger[-1,0]/den,ledger[-1,1]/den];computed={'velocity_error':float(np.linalg.norm(ax-refv)/norm),'pressure_error':float(np.linalg.norm(pressure-rp)/np.linalg.norm(rp)),'transverse_fraction':float(np.linalg.norm(np.column_stack((tr,v[:,2])))/norm),'port_flow_error':[float(abs(x-flux(T))/flux(T)) for x in flow]};prior=rec['reference_errors'];assert all(abs(computed[k]-prior[k])<=1e-12 for k in ('velocity_error','pressure_error','transverse_fraction')) and np.max(abs(np.array(computed['port_flow_error'])-prior['port_flow_error']))<=1e-12;checks.update({'velocity':computed['velocity_error']<=.05,'pressure':computed['pressure_error']<=.1,'transverse':computed['transverse_fraction']<=.01,'port_flow':max(computed['port_flow_error'])<=.1});states[key]=(velocity,sel,norm)
  else:checks.update({'velocity':False,'pressure':False,'transverse':False,'port_flow':False})
  results[key]={'checks':checks,'passed':all(checks.values()),'completed':rec['completed'],'steps':rec['steps_completed'],'reason':rec['stopped_reason'],'metrics':computed,'first_step_error':firsterr,'terminal_step_error':lasterr,'terminal_ledger_error_kg':ledgerr,'independent_mass_residual_relative':mass,'ghost_first':firstghost,'ghost_terminal':lastghost,'archived_endpoint_error':archived}
 sensitivity={}
 for mode in ('baseline','affine','wall'):
  keys=[f'n16-{f}x-{mode}' for f in (1,2,4)]
  if not all(k in states for k in keys):sensitivity[mode]={'passed':False,'missing':True};continue
  a,b,c=[states[k] for k in keys];d12=float(np.linalg.norm((a[0]-b[0])[a[1]])/a[2]);d24=float(np.linalg.norm((b[0]-c[0])[a[1]])/a[2]);sensitivity[mode]={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'passed':bool(d12<=.02 and d24<=.02 and d24<=d12)}
 candidates={m:bool(sensitivity[m]['passed'] and all(results[f'n{n}-{f}x-{m}']['passed'] for n,f in ((8,1),(16,1),(16,2),(16,4)))) for m in ('affine','wall')};passed=any(candidates.values())
 audit={'schema':'pressure-oblique-local-fit-min4-audit-v1','status':'passed' if passed else 'failed','audit_integrity':'passed','run_sha256':sha(root/'run.json'),'audit_script_sha256':sha(Path(__file__)),'results':results,'sensitivity':sensitivity,'candidate_oblique_gates_passed':candidates,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False};(root/'audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps({'status':audit['status'],'sensitivity':sensitivity}))
if __name__=='__main__':main()
