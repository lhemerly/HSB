#!/usr/bin/env python3
"""Research one-hop wall balance with halfway pressure links."""
import gzip,json,resource,sys,time
from pathlib import Path
import numpy as np
from pressure_oblique_linearized_mode import reduced,operators
from audit_sparse_pressure_replay import C,O,W
from audit_sparse_pressure_vulkan import field
from audit_fractional_angle_holdout import geometric_reference,exact,flux,L,H,MU,RHO,G,T
from run_pressure_oblique_blend_diagnostic import sha

def save(p,a):
 with gzip.open(p,'xb',compresslevel=6) as f:f.write(np.asarray(a,dtype='<f8').tobytes())
def clean(value):
 if isinstance(value,float) and not np.isfinite(value):return None
 if isinstance(value,list):return [clean(x) for x in value]
 if isinstance(value,dict):return {k:clean(v) for k,v in value.items()}
 return value
def main():
 source=Path(sys.argv[1]);mode=sys.argv[2];out=Path(sys.argv[3]);assert mode=='edge';out.mkdir();start=time.monotonic();r,base,pull,nodes,frac,boundary,adjacent,inside,ratio,outside=reduced(source);assert (r['n'],r['steps']) in ((8,91),(16,363),(16,726),(16,1452));idx=np.fromfile(source/'indices.u32','<u4');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');n=len(base);assert len(initial)==4*n and all(np.array_equal(initial[:n],initial[z*n:(z+1)*n]) for z in range(4));_,_,omega=operators(r,pull,nodes,frac,boundary,adjacent,inside,np.ones_like(ratio));offset=float(np.float32(W.sum()-1.));mass_scale=r['density_kg_m3']*r['spacing_m']**3
 def eq(delta,u):
  cu=u@C.T;v=(u*u).sum(axis=1);return W[None,:]*(delta[:,None]+(1+delta[:,None])*(3*cu+4.5*cu*cu-1.5*v[:,None]))
 nx,ny,_=r['dimensions'];h=r['spacing_m']
 # Every applied wall link is reflected in the saved topology and hits the
 # physical planar wall before either pressure cap.
 lookup={int(d):i for i,d in enumerate(base)};fluid=set(map(int,inside));wall_links=[];fallback={'no_wall':0,'cap_first_or_tied':0,'missing_second_fluid':0}
 for row,i in enumerate(inside):
  cell=int(base[i]);ix=cell%nx;iy=cell//nx%ny;x=(ix+.5-nx/2+r['phase_x_h'])*h;y=(iy+.5-ny/2+r['phase_y_h'])*h;ax=x*r['cos']+y*r['sin']+L/2;rad=-x*r['sin']+y*r['cos']+H/2
  assert 0<ax<L and 0<rad<H
  for q in range(1,19):
   if int(pull[i,q])!=int(i)*19+int(O[q]):continue
   dx=-int(C[q,0]);dy=-int(C[q,1]);ds=h*(dx*r['cos']+dy*r['sin']);dr=h*(-dx*r['sin']+dy*r['cos']);hit=None
   if dr<0 and rad+dr<=0:hit=-rad/dr
   elif dr>0 and rad+dr>=H:hit=(H-rad)/dr
   if hit is None:fallback['no_wall']+=1;continue
   assert 0<hit<=1+1e-12
   cap=None
   if ds<0 and ax+ds<=0:cap=-ax/ds
   elif ds>0 and ax+ds>=L:cap=(L-ax)/ds
   if cap is not None and cap<=hit+1e-10:fallback['cap_first_or_tied']+=1;continue
   other=-1
   if hit<.5:
    jx=ix+int(C[q,0]);jy=iy+int(C[q,1]);dense=jy*nx+jx
    if not (0<=jx<nx and 0<=jy<ny and dense in lookup and lookup[dense] in fluid):fallback['missing_second_fluid']+=1;continue
    other=lookup[dense]
   wall_links.append({'cell':cell,'q_index':q,'fraction':float(hit),'other':int(base[other]) if other>=0 else -1,'row':row,'side':0 if dr<0 else 1})
 wall_rows=np.array([v['row'] for v in wall_links],dtype=int);wall_q=np.array([v['q_index'] for v in wall_links],dtype=int);wall_fraction=np.array([v['fraction'] for v in wall_links]);wall_other=np.array([lookup[v['other']] if v['other']>=0 else 0 for v in wall_links],dtype=int)
 assert len(wall_links)>0 and np.all((wall_fraction>0)&(wall_fraction<=1+1e-12))
 groups=[np.unique([v['row'] for v in wall_links if v['side']==side]) for side in (0,1)];assert all(len(g)>0 for g in groups) and not np.intersect1d(*groups).size
 edges=[];edge_counts=[];degrees=np.zeros(len(inside),dtype=int)
 for group in groups:
  byxy={(int(base[inside[j]])%nx,int(base[inside[j]])//nx):int(j) for j in group};assert len(byxy)==len(group);start_edges=len(edges);adj={int(j):set() for j in group}
  for (x,y),i in byxy.items():
   for dx in (-1,0,1):
    for dy in (-1,0,1):
     j=byxy.get((x+dx,y+dy))
     if j is not None and i<j:edges.append((i,j));adj[i].add(j);adj[j].add(i);degrees[i]+=1;degrees[j]+=1
  seen=set();todo=[int(group[0])]
  while todo:
   i=todo.pop()
   if i not in seen:seen.add(i);todo.extend(adj[i]-seen)
  assert len(seen)==len(group);edge_counts.append(len(edges)-start_edges)
 edge_a=np.array([e[0] for e in edges],dtype=int);edge_b=np.array([e[1] for e in edges],dtype=int);degree=int(degrees.max());assert degree>0
 marks=np.full(n,-1,dtype=int);marks[boundary]=nodes[:,2].astype(int)-1;incoming=pull[inside];source_ports=marks[incoming//19];rows,q=np.where(source_ports>=0);transfer_sources=incoming[rows,q];transfer_outgoing=inside[rows]*19+O[q];transfer_port=source_ports[rows,q]
 inventory_path=Path(__file__).resolve().parents[1]/'docs/evidence/pressure-oblique-linkwise-feasibility-analysis.json';inventory=json.loads(inventory_path.read_text())['cases'][f"n{r['n']}-1x-exact"]['links'];by_slot={(v['cell'],v['direction']):v for v in inventory};assert len(by_slot)==len(rows)
 caps=[by_slot[(int(base[inside[a]]),int(b))] for a,b in zip(rows,q)];assert all(v['classification']=='cap_first' and v['port']==int(p)+1 and v['ghost']==int(base[int(s)//19]) for v,p,s in zip(caps,transfer_port,transfer_sources))
 fractions=np.array([v['fraction'] for v in caps]);has_inward=np.array([v['inward_one'] is not None for v in caps]);neighbor=np.array([lookup[v['inward_one']] if v['inward_one'] is not None else 0 for v in caps]);cells=inside[rows];assert all(int(j) in fluid for j in neighbor[has_inward]);assert not set(zip(rows,q)) & set(zip(wall_rows,wall_q))
 scale=r['density_kg_m3']*(h/r['timestep_s'])**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[transfer_port]
 mass=lambda s:float(np.sum(s[inside]+W)*mass_scale*4);state=initial[:n].copy();pre=state.copy();initial_mass=mass(state);ledger=[];first=None;before=None;before_pre=None;peak=0.;cause=None;max_cell_balance=0.;max_patch_balance=0.;max_edge_balance=0.;max_edge_antisymmetry=0.;edge_absolute_sum=0.;max_collision_balance=0.
 for t in range(1,r['steps']+1):
  before=state;before_pre=pre;flat=before.ravel();stream=flat[incoming].copy();state=np.zeros_like(before);wall_mass=0.;raw_mass=0.;rest_mass=0.
  p=before[cells];delta=offset+p.sum(axis=1);u=(p@C)/(1+delta)[:,None]
  eqtarget=eq(target,u);idxrow=np.arange(len(rows));even_target=(eqtarget[idxrow,q]+eqtarget[idxrow,O[q]])/2
  stream[rows,q]=-before[cells,O[q]]+2*even_target
  reflected=before[inside[wall_rows],O[wall_q]];qf=wall_fraction;new=np.where(qf>=.5,reflected/(2*qf)+(2*qf-1)*before[inside[wall_rows],wall_q]/(2*qf),2*qf*reflected+(1-2*qf)*before[wall_other,O[wall_q]])
  link_delta=new-stream[wall_rows,wall_q];per_cell=np.bincount(wall_rows,weights=link_delta,minlength=len(inside));raw_mass=float(np.sum(link_delta)*mass_scale*4);stream[wall_rows,wall_q]=new
  edge_flux=(per_cell[edge_a]-per_cell[edge_b])/(degree+1);reverse_flux=(per_cell[edge_b]-per_cell[edge_a])/(degree+1);transfer=np.zeros(len(inside));np.add.at(transfer,edge_a,edge_flux);np.add.at(transfer,edge_b,reverse_flux)
  before_rest=stream[:,0].copy();stream[:,0]+= -per_cell+transfer
  rest_change=stream[:,0]-before_rest;rest_mass=float(np.sum(rest_change)*mass_scale*4);wall_mass=raw_mass+rest_mass;max_cell_balance=max(max_cell_balance,float(np.max(abs(per_cell+rest_change))));max_patch_balance=max(max_patch_balance,*(abs(float(np.sum(per_cell[group]+rest_change[group]))) for group in groups));max_edge_balance=max(max_edge_balance,float(np.max(abs(per_cell+rest_change-transfer))));max_edge_antisymmetry=max(max_edge_antisymmetry,float(np.max(abs(edge_flux+reverse_flux))));edge_absolute_sum+=float(np.abs(edge_flux).sum())*4
  pre=np.zeros_like(before);pre[inside]=stream;delta=offset+stream.sum(axis=1);velocity=(stream@C)/(1+delta)[:,None];state[inside]=stream-omega*(stream-eq(delta,velocity))
  collision_per_cell=(state[inside]-stream).sum(axis=1);collision_raw=float(np.sum(collision_per_cell)*mass_scale*4);collision_before=state[inside,0].copy()
  state[inside,0]-=collision_per_cell
  collision_rest_change=state[inside,0]-collision_before;collision_rest=float(np.sum(collision_rest_change)*mass_scale*4);max_collision_balance=max(max_collision_balance,float(np.max(abs(collision_per_cell+collision_rest_change))))
  collision=float(np.sum(state[inside]-stream)*mass_scale*4);transfer=np.bincount(transfer_port,weights=stream[rows,q]-flat[transfer_outgoing],minlength=2)*(-mass_scale*4);ledger.append([*transfer,collision,wall_mass,raw_mass,rest_mass,collision_raw,collision_rest])
  if t==1:first=state.copy()
  physical=state[inside];finite=bool(np.isfinite(physical).all());positive=bool(finite and np.all(physical+W>0));density=1+offset+physical.sum(axis=1);u=(physical@C)/density[:,None] if finite and np.all(density!=0) else np.full((len(inside),3),np.nan);mach=float(np.max(np.linalg.norm(u,axis=1))*np.sqrt(3)) if np.isfinite(u).all() else None
  if mach is not None:peak=max(peak,mach)
  if not finite or not positive or mach is None or mach>.15:
   cause='nonfinite' if not finite or mach is None else ('nonpositive' if not positive else 'mach');break
 for name,value in [('first',first),('before',before),('before_pre',before_pre),('terminal',state),('terminal_pre',pre),('ledger',np.asarray(ledger))]:save(out/(name+'.f64.gz'),value)
 metrics=None;final_mass=mass(state);residual=final_mass-initial_mass+float(np.sum(np.asarray(ledger)[:,:2]))-float(np.sum(np.asarray(ledger)[:,2]))
 if cause is None:
  rho,velocity=field(np.tile(state,(4,1)),r);eo,_,_,_,ss,rr=geometric_reference(r);sel=eo[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);ref=exact(rr[idx][sel],T);norm=np.linalg.norm(ref);rp=G*(L/2-ss[idx][sel]);v=velocity[sel];ax=v[:,0]*r['cos']+v[:,1]*r['sin'];tr=-v[:,0]*r['sin']+v[:,1]*r['cos'];p=(rho[sel]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;den=RHO*r['timestep_s']*4*r['spacing_m'];flow=[-ledger[-1][0]/den,ledger[-1][1]/den];metrics={'velocity_error':float(np.linalg.norm(ax-ref)/norm),'pressure_error':float(np.linalg.norm(p-rp)/np.linalg.norm(rp)),'transverse_fraction':float(np.linalg.norm(np.column_stack((tr,v[:,2])))/norm),'port_flow_error':[float(abs(x-flux(T))/flux(T)) for x in flow]}
 result={'mode':mode,'cap_links':caps,'missing_inward_count':int(np.count_nonzero(~has_inward)),'inventory_sha256':sha(inventory_path),'wall_links':wall_links,'wall_fallback':fallback,'steps_requested':r['steps'],'steps_completed':t,'stopped_reason':cause,'peak_mach_including_terminal':peak,'terminal_mach':mach,'completed':cause is None,'initial_mass_kg':initial_mass,'mass_residual_relative':abs(residual)/initial_mass,'mass_without_any_source_subtraction':abs(residual+float(np.sum(np.asarray(ledger)[:,2])))/initial_mass,'expanded_mass_residual_relative':abs(residual-float(np.sum(np.asarray(ledger)[:,3])))/initial_mass,'wall_mass_kg':float(np.sum(np.asarray(ledger)[:,3])),'wall_raw_mass_kg':float(np.sum(np.asarray(ledger)[:,4])),'wall_rest_mass_kg':float(np.sum(np.asarray(ledger)[:,5])),'wall_absolute_accumulated_kg':np.sum(np.abs(np.asarray(ledger)[:,3:6]),axis=0).tolist(),'max_cell_balance_population':max_cell_balance,'max_patch_balance_population':max_patch_balance,'patch_cell_counts':[int(len(g)) for g in groups],'edge_counts':edge_counts,'maximum_degree':degree,'max_edge_balance_population':max_edge_balance,'max_edge_antisymmetry_population':max_edge_antisymmetry,'edge_absolute_sum_population_four_planes':edge_absolute_sum,'max_collision_balance_population':max_collision_balance,'collision_raw_mass_kg':float(np.sum(np.asarray(ledger)[:,6])),'collision_rest_mass_kg':float(np.sum(np.asarray(ledger)[:,7])),'collision_absolute_accumulated_kg':np.sum(np.abs(np.asarray(ledger)[:,[2,6,7]]),axis=0).tolist(),'reference_errors':metrics,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'outputs':{p.name:sha(p) for p in out.glob('*.gz')}};result=clean(result);(out/'report.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,allow_nan=False),flush=True)
if __name__=='__main__':main()
