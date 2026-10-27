#!/usr/bin/env python3
"""Scalar full-3D first/last replay of the research one-hop wall balance."""
import gzip,json,math,sys,time
from pathlib import Path
import numpy as np
from audit_pressure_oblique_exact_cap import wall_geometry,bfl_values
from audit_sparse_pressure_replay import C,O,W
from audit_sparse_pressure_vulkan import field
from audit_fractional_angle_holdout import geometric_reference,exact,flux,L,RHO,G,T
from run_pressure_oblique_blend_diagnostic import ROOT,sha

def read(path,width=19):
 with gzip.open(path,'rb') as f:return np.frombuffer(f.read(),'<f8').reshape(-1,width)

def reconstruct(old,oldpre,idx,src,nodes,original,r,caps):
 nx,ny,nz=r['dimensions'];plane=nx*ny;assert nz==4
 inverse={int(d):i for i,d in enumerate(idx)};inside,wall,_=wall_geometry(idx,src,original,r);lookuprow={int(c):k for k,c in enumerate(inside)}
 offset=float(np.float32(W.sum()-1.));tau=.5+3*(r['viscosity_pa_s']/r['density_kg_m3'])*r['timestep_s']/r['spacing_m']**2;omega=float(np.float32(1/tau));scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3;mass_scale=r['density_kg_m3']*r['spacing_m']**3
 stream=old.ravel()[src[inside]].copy();exchanges=[0.,0.];capvalues=[]
 def moments(p):
  d=offset+sum(float(x) for x in p);u=[sum(float(p[k])*int(C[k,j]) for k in range(19))/(1+d) for j in range(3)];return d,u
 def even(q,d,u):
  cu=sum(u[j]*int(C[q,j]) for j in range(3));speed=sum(v*v for v in u);return float(W[q])*(d+(1+d)*(4.5*cu*cu-1.5*speed))
 for z in range(4):
  for v in caps:
   cell=v['cell']+z*plane;i=inverse[cell];row=lookuprow[i];q=v['direction'];op=int(O[q]);assert int(idx[int(src[i,q])//19])%plane==v['ghost'] and int(src[i,q])%19==q
   _,u=moments(old[i]);port=v['port'];target=float(np.float32(r['pressure_pa'][port-1]/scale))
   result=-float(old[i,op])+2*even(q,target,u)
   stream[row,q]=result;exchanges[port-1]-=(result-float(old[i,op]))*mass_scale;capvalues.append(result)
 values=bfl_values(old,inside,wall);deltas={};groups={}
 for (row,cell,q,_,_,_),v in zip(wall,values):
  dr=float(C[q,0])*r['sin']-float(C[q,1])*r['cos'];assert dr!=0;side=0 if dr<0 else 1;z=int(idx[cell])//plane;groups.setdefault((z,side),set()).add(row)
  deltas[row]=deltas.get(row,0.)+v-float(stream[row,q]);stream[row,q]=v
 assert len(groups)==8 and sum(len(g) for g in groups.values())==len(set().union(*groups.values()))==len(deltas)
 graph={};counts={};degrees={i:0 for i in deltas}
 for key,group in groups.items():
  pairs=[];g=sorted(group)
  for position,i in enumerate(g):
   ci=int(idx[inside[i]]);xi=ci%nx;yi=ci//nx%ny
   for j in g[position+1:]:
    cj=int(idx[inside[j]]);xj=cj%nx;yj=cj//nx%ny
    if max(abs(xi-xj),abs(yi-yj))==1:pairs.append((i,j));degrees[i]+=1;degrees[j]+=1
  visited=set();todo=[g[0]]
  while todo:
   i=todo.pop()
   if i in visited:continue
   visited.add(i);todo.extend(b if i==a else a for a,b in pairs if i in (a,b))
  assert visited==group;graph[key]=pairs;counts[key]=len(pairs)
 degree=max(degrees.values());assert degree>0
 raw=sum(deltas.values())*mass_scale;rest=0.;maxwall=0.;maxpatch=0.;maxedge=0.;maxanti=0.
 for key,group in groups.items():
  transfer={i:0. for i in group}
  for i,j in graph[key]:
   f=(deltas[i]-deltas[j])/(degree+1);reverse=(deltas[j]-deltas[i])/(degree+1);transfer[i]+=f;transfer[j]+=reverse;maxanti=max(maxanti,abs(f+reverse))
  balance=0.
  for row in sorted(group):
   before=float(stream[row,0]);stream[row,0]=before-deltas[row]+transfer[row];adjust=float(stream[row,0])-before;rest+=adjust*mass_scale;local=deltas[row]+adjust;balance+=local;maxwall=max(maxwall,abs(local));maxedge=max(maxedge,abs(local-transfer[row]))
  maxpatch=max(maxpatch,abs(balance))
 graphinfo={'degree':degree,'edge_counts':[counts[(0,s)] for s in (0,1)]};assert all(counts[(z,s)]==counts[(0,s)] for z in range(4) for s in (0,1))
 pre=np.zeros_like(old);pre[inside]=stream;out=np.zeros_like(old);collision_raw=0.;collision_rest=0.;maxcollision=0.
 for row,cell in enumerate(inside):
  d,u=moments(stream[row]);speed=sum(v*v for v in u)
  for q in range(19):
   cu=sum(u[j]*int(C[q,j]) for j in range(3));eq=float(W[q])*(d+(1+d)*(3*cu+4.5*cu*cu-1.5*speed));out[cell,q]=stream[row,q]-omega*(stream[row,q]-eq)
  change=sum(float(out[cell,q])-float(stream[row,q]) for q in range(19));collision_raw+=change*mass_scale
  before=float(out[cell,0]);out[cell,0]=before-change;adjust=float(out[cell,0])-before;collision_rest+=adjust*mass_scale;maxcollision=max(maxcollision,abs(change+adjust))
 collision=sum(float(out[cell,q])-float(stream[row,q]) for row,cell in enumerate(inside) for q in range(19))*mass_scale
 return out,pre,np.array([*exchanges,collision,raw+rest,raw,rest,collision_raw,collision_rest]),maxwall,maxcollision,maxpatch,maxedge,maxanti,graphinfo

def main():
 work=Path(sys.argv[1]);start=time.monotonic();run=json.loads((work/'run.json').read_text());assert len(run['cases'])==4
 for path,digest in run['source_sha256'].items():assert sha(work/'sources'/path)==sha(ROOT/path)==digest
 inventory=json.loads((ROOT/'docs/evidence/pressure-oblique-linkwise-feasibility-analysis.json').read_text());assert sha(ROOT/'docs/evidence/pressure-oblique-linkwise-feasibility-analysis.json')==run['inventory_sha256']
 prior=Path('/dev/shm/heart-oblique-wall-patch-balance-v1');assert sha(prior/'run.json')=='ded04a511d9d996f85a771ec4effd3dcbd3256e6fd7ff412451b76a7ce2e9492'
 results={};states={}
 for key,meta in run['cases'].items():
  assert meta['exit_code']==0 and not meta['timeout'] and not meta['rss_exceeded'] and sha(work/(key+'.stdout'))==meta['stdout_sha256'] and sha(work/(key+'.stderr'))==meta['stderr_sha256']
  source=ROOT/meta['source']
  for f,h in meta['input_hashes'].items():assert sha(source/f)==h
  r=json.loads((source/'report.json').read_text());idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);original=np.fromfile(source/'original.u8','u1');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8')
  case=work/key;report=json.loads((case/'report.json').read_text());assert report==json.loads((work/(key+'.stdout')).read_text())
  for f,h in report['outputs'].items():assert sha(case/f)==h
  caps=inventory['cases'][f"n{r['n']}-1x-exact"]['links'];assert sorted(report['cap_links'],key=lambda x:(x['cell'],x['direction']))==caps and report['missing_inward_count']==sum(x['inward_one'] is None for x in caps)
  first=np.tile(read(case/'first.f64.gz'),(4,1));before=np.tile(read(case/'before.f64.gz'),(4,1));before_pre=np.tile(read(case/'before_pre.f64.gz'),(4,1));terminal=np.tile(read(case/'terminal.f64.gz'),(4,1));terminal_pre=np.tile(read(case/'terminal_pre.f64.gz'),(4,1));ledger=read(case/'ledger.f64.gz',8);assert len(ledger)==report['steps_completed']
  first_ref,_,first_ledger,first_wall,first_col,first_patch,first_edge,first_anti,graphinfo=reconstruct(initial,initial,idx,src,nodes,original,r,caps)
  final_ref,pre_ref,last_ledger,last_wall,last_col,last_patch,last_edge,last_anti,graphinfo2=reconstruct(before,before_pre,idx,src,nodes,original,r,caps)
  assert graphinfo==graphinfo2=={'degree':report['maximum_degree'],'edge_counts':report['edge_counts']}
  err=max(float(np.max(abs(first_ref-first))),float(np.max(abs(final_ref-terminal))),float(np.max(abs(pre_ref-terminal_pre))));ledgerr=max(float(np.max(abs(first_ledger-ledger[0]))),float(np.max(abs(last_ledger-ledger[-1]))));assert err<=1e-12 and ledgerr<=1e-17
  mask=original[idx].astype(bool);mass_scale=r['density_kg_m3']*r['spacing_m']**3;m0=float(np.sum(initial[mask]+W)*mass_scale);mf=float(np.sum(terminal[mask]+W)*mass_scale);balance=abs(mf-m0+float(ledger[:,:2].sum()))/m0
  wall=abs(float(ledger[:,3].sum()))/m0;collision=abs(float(ledger[:,2].sum()))/m0;assert abs(balance-report['mass_without_any_source_subtraction'])<=1e-12
  finite=np.isfinite(terminal[mask]).all();positive=bool(finite and np.all(terminal[mask]+W>0));checks={'completed':report['completed'],'positive_terminal':positive,'peak_mach':report['peak_mach_including_terminal']<=.15,'mass':balance<=1e-8,'wall_source':wall<=1e-8,'collision_source':collision<=1e-8,'cell_wall':max(first_wall,last_wall,report['max_cell_balance_population'])<=1e-12,'cell_collision':max(first_col,last_col,report['max_collision_balance_population'])<=1e-12,'patch_wall':max(first_patch,last_patch,report['max_patch_balance_population'])<=1e-12,'edge_balance':max(first_edge,last_edge,report['max_edge_balance_population'])<=1e-12,'edge_antisymmetry':max(first_anti,last_anti,report['max_edge_antisymmetry_population'])<=1e-12}
  computed=None
  if report['completed']:
   rho,v=field(terminal,r);eo,_,_,_,ss,rr=geometric_reference(r);select=eo[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);ref=exact(rr[idx][select],T);norm=np.linalg.norm(ref);p_ref=G*(L/2-ss[idx][select]);velocity=v[select];ax=velocity[:,0]*r['cos']+velocity[:,1]*r['sin'];cross=-velocity[:,0]*r['sin']+velocity[:,1]*r['cos'];pressure=(rho[select]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;den=RHO*r['timestep_s']*4*r['spacing_m'];flows=[-ledger[-1,0]/den,ledger[-1,1]/den]
   computed={'velocity_error':float(np.linalg.norm(ax-ref)/norm),'pressure_error':float(np.linalg.norm(pressure-p_ref)/np.linalg.norm(p_ref)),'transverse_fraction':float(np.linalg.norm(np.column_stack((cross,velocity[:,2])))/norm),'port_flow_error':[float(abs(x-flux(T))/flux(T)) for x in flows]};saved=report['reference_errors'];assert all(abs(computed[x]-saved[x])<1e-12 for x in ('velocity_error','pressure_error','transverse_fraction')) and np.max(abs(np.array(computed['port_flow_error'])-saved['port_flow_error']))<1e-12
   checks.update({'velocity':computed['velocity_error']<=.05,'pressure':computed['pressure_error']<=.1,'transverse':computed['transverse_fraction']<=.01,'flow':max(computed['port_flow_error'])<=.1});states[key]=(v,select,norm)
  else:checks.update({'velocity':False,'pressure':False,'transverse':False,'flow':False})
  control_key=key.replace('-edge','-patch');previous=json.loads((prior/'run.json').read_text());control=json.loads((prior/control_key/'report.json').read_text());assert sha(prior/(control_key+'.stdout'))==previous['cases'][control_key]['stdout_sha256'] and control==json.loads((prior/(control_key+'.stdout')).read_text())
  results[key]={'checks':checks,'passed':all(checks.values()),'reason':report['stopped_reason'],'steps':report['steps_completed'],'metrics':computed,'missing_inward_count':report['missing_inward_count'],'patch_cell_counts':report['patch_cell_counts'],'edge_counts':report['edge_counts'],'maximum_degree':report['maximum_degree'],'max_edge_balance':report['max_edge_balance_population'],'max_edge_antisymmetry':report['max_edge_antisymmetry_population'],'edge_absolute_sum_population_four_planes':report['edge_absolute_sum_population_four_planes'],'max_local_wall_imbalance':report['max_cell_balance_population'],'max_patch_wall_imbalance':report['max_patch_balance_population'],'max_reconstruction_error':err,'max_ledger_error_kg':ledgerr,'mass_without_sources':balance,'wall_source':wall,'collision_source':collision,'control_metrics':control['reference_errors']}
 keys=['n16-1x-edge','n16-2x-edge','n16-4x-edge']
 if all(k in states for k in keys):
  a,b,c=[states[k] for k in keys];d12=float(np.linalg.norm((a[0]-b[0])[a[1]])/a[2]);d24=float(np.linalg.norm((b[0]-c[0])[a[1]])/a[2]);sensitivity={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'passed':bool(d12<=.02 and d24<=.02 and d24<=d12)}
 else:sensitivity={'missing':True,'passed':False}
 passed=sensitivity['passed'] and all(x['passed'] for x in results.values());audit={'schema':'pressure-oblique-wall-edge-balance-audit-v1','status':'passed' if passed else 'failed','audit_integrity':'passed','candidate_gates_passed':passed,'run_sha256':sha(work/'run.json'),'audit_script_sha256':sha(Path(__file__)),'results':results,'sensitivity':sensitivity,'wall_s':time.monotonic()-start};(work/'audit.json').write_text(json.dumps(audit,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':audit['status'],'results':results,'sensitivity':sensitivity},indent=2))
if __name__=='__main__':main()
