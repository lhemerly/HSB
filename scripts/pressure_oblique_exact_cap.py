#!/usr/bin/env python3
"""Experimental exact pressure-cap fraction with balanced wall and collision."""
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
 source=Path(sys.argv[1]);mode=sys.argv[2];out=Path(sys.argv[3]);assert mode in ('both','exact');out.mkdir();start=time.monotonic();r,base,pull,nodes,frac,boundary,adjacent,inside,ratio,outside=reduced(source);assert (r['n'],r['steps']) in ((8,91),(16,363),(16,726),(16,1452));nodes_full=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);fractions_full=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2);plane=r['dimensions'][0]*r['dimensions'][1];groups=[np.flatnonzero(nodes_full[:,0]//plane==z) for z in range(4)];true_fractions=fractions_full[groups[0],0];assert len(true_fractions)==len(nodes) and np.all(np.isfinite(true_fractions)) and np.all((true_fractions>0)&(true_fractions<=1));assert all(np.allclose(fractions_full[g,0],true_fractions,rtol=0,atol=1e-12) for g in groups);frac=true_fractions if mode=='exact' else frac;idx=np.fromfile(source/'indices.u32','<u4');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');n=len(base);assert len(initial)==4*n and all(np.array_equal(initial[:n],initial[z*n:(z+1)*n]) for z in range(4));_,original,omega=operators(r,pull,nodes,frac,boundary,adjacent,inside,np.ones_like(ratio));offset=float(np.float32(W.sum()-1.));mass_scale=r['density_kg_m3']*r['spacing_m']**3
 def eq(delta,u):
  cu=u@C.T;v=(u*u).sum(axis=1);return W[None,:]*(delta[:,None]+(1+delta[:,None])*(3*cu+4.5*cu*cu-1.5*v[:,None]))
 nx,ny,_=r['dimensions'];h=r['spacing_m']
 # Physical y is an irrelevant constant: coordinates are normalized by h.
 xy=np.column_stack((base%nx,base//nx%ny)).astype('i8')
 tangent=-xy[:,0]*r['sin']+xy[:,1]*r['cos']
 stencil=[]
 for b in boundary:
  delta=xy[inside]-xy[b];dist=(delta*delta).sum(axis=1);candidates=inside[dist<=9]
  assert len(candidates)>0
  target=tangent[b];below=[int(i) for i in candidates if tangent[i]<=target];above=[int(i) for i in candidates if tangent[i]>=target]
  def choice(items):return min(items,key=lambda i:(abs(float(tangent[i]-target)),int(((xy[i]-xy[b])**2).sum()),int(base[i])))
  if not below or not above:
   pick=choice(below or above);pair=[pick,pick];weights=[1.,0.]
  else:
   lo,hi=choice(below),choice(above);span=float(tangent[hi]-tangent[lo])
   if span==0:pair=[lo,lo];weights=[1.,0.]
   else:
    a=float((target-tangent[lo])/span);assert 0<=a<=1;pair=[lo,hi];weights=[1-a,a]
  stencil.append({'ghost':int(base[b]),'neighbors':[int(base[i]) for i in pair],'weights':weights,'candidates':len(candidates)})
 select=np.array([[np.searchsorted(base,j) for j in x['neighbors']] for x in stencil]);weight=np.array([x['weights'] for x in stencil]);assert np.all(weight>=0) and np.allclose(weight.sum(axis=1),1,atol=1e-15)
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
   wall_links.append({'cell':cell,'q_index':q,'fraction':float(hit),'other':int(base[other]) if other>=0 else -1,'row':row})
 wall_rows=np.array([v['row'] for v in wall_links],dtype=int);wall_q=np.array([v['q_index'] for v in wall_links],dtype=int);wall_fraction=np.array([v['fraction'] for v in wall_links]);wall_other=np.array([lookup[v['other']] if v['other']>=0 else 0 for v in wall_links],dtype=int)
 assert len(wall_links)>0 and np.all((wall_fraction>0)&(wall_fraction<=1+1e-12))
 marks=np.full(n,-1,dtype=int);marks[boundary]=nodes[:,2].astype(int)-1;incoming=pull[inside];source_ports=marks[incoming//19];rows,q=np.where(source_ports>=0);transfer_sources=incoming[rows,q];transfer_outgoing=inside[rows]*19+O[q];transfer_port=source_ports[rows,q]
 mass=lambda s:float(np.sum(s[inside]+W)*mass_scale*4);state=initial[:n].copy();initial_mass=mass(state);ledger=[];first=None;before=None;peak=0.;cause=None;max_cell_balance=0.;max_collision_balance=0.
 for t in range(1,r['steps']+1):
  before=state;flat=before.ravel();stream=flat[incoming].copy();state=original(flat).reshape(-1,19);wall_mass=0.;raw_mass=0.;rest_mass=0.
  if mode in ('both','exact'):
   reflected=before[inside[wall_rows],O[wall_q]];qf=wall_fraction;new=np.where(qf>=.5,reflected/(2*qf)+(2*qf-1)*before[inside[wall_rows],wall_q]/(2*qf),2*qf*reflected+(1-2*qf)*before[wall_other,O[wall_q]])
   link_delta=new-stream[wall_rows,wall_q];per_cell=np.bincount(wall_rows,weights=link_delta,minlength=len(inside));raw_mass=float(np.sum(link_delta)*mass_scale*4);stream[wall_rows,wall_q]=new
   before_rest=stream[:,0].copy()
   if mode in ('both','exact'):stream[:,0]-=per_cell
   rest_change=stream[:,0]-before_rest;rest_mass=float(np.sum(rest_change)*mass_scale*4);wall_mass=raw_mass+rest_mass;max_cell_balance=max(max_cell_balance,float(np.max(abs(per_cell+rest_change))))
   delta=offset+stream.sum(axis=1);velocity=(stream@C)/(1+delta)[:,None];state[inside]=stream-omega*(stream-eq(delta,velocity))
  collision_per_cell=(state[inside]-stream).sum(axis=1);collision_raw=float(np.sum(collision_per_cell)*mass_scale*4);collision_before=state[inside,0].copy()
  if mode in ('both','exact'):state[inside,0]-=collision_per_cell
  collision_rest_change=state[inside,0]-collision_before;collision_rest=float(np.sum(collision_rest_change)*mass_scale*4);max_collision_balance=max(max_collision_balance,float(np.max(abs(collision_per_cell+collision_rest_change))))
  if mode in ('both','exact'):
   adj=state[adjacent];d=offset+adj.sum(axis=1);u=(adj@C)/(1+d)[:,None];scale=r['density_kg_m3']*(h/r['timestep_s'])**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];ghost=np.where(frac==1,target,d+(target-d)/frac);state[boundary]=eq(ghost,u)+adj-eq(d,u)
  if mode in ('both','exact'):
   adj=state[adjacent];d=offset+adj.sum(axis=1);u=(adj@C)/(1+d)[:,None];scale=r['density_kg_m3']*(h/r['timestep_s'])**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];ghost=np.where(frac==1,target,d+(target-d)/frac)
   sample=state[select];sample_delta=offset+sample.sum(axis=2);sample_velocity=(sample@C)/(1+sample_delta)[:,:,None];desired=(sample_velocity*weight[:,:,None]).sum(axis=1);state[boundary]+=eq(ghost,desired)-eq(ghost,u)
  collision=float(np.sum(state[inside]-stream)*mass_scale*4);transfer=np.bincount(transfer_port,weights=flat[transfer_sources]-flat[transfer_outgoing],minlength=2)*(-mass_scale*4);ledger.append([*transfer,collision,wall_mass,raw_mass,rest_mass,collision_raw,collision_rest])
  if t==1:first=state.copy()
  finite=bool(np.isfinite(state).all());positive=bool(finite and np.all(state+W>0));density=1+offset+state.sum(axis=1);u=(state@C)/density[:,None] if finite and np.all(density!=0) else np.full((n,3),np.nan);mach=float(np.max(np.linalg.norm(u,axis=1))*np.sqrt(3)) if np.isfinite(u).all() else None
  if mach is not None:peak=max(peak,mach)
  if not finite or not positive or mach is None or mach>.15:
   cause='nonfinite' if not finite or mach is None else ('nonpositive' if not positive else 'mach');break
 for name,value in [('first',first),('before',before),('terminal',state),('ledger',np.asarray(ledger))]:save(out/(name+'.f64.gz'),value)
 metrics=None;final_mass=mass(state);residual=final_mass-initial_mass+float(np.sum(np.asarray(ledger)[:,:2]))-float(np.sum(np.asarray(ledger)[:,2]))
 if cause is None:
  rho,velocity=field(np.tile(state,(4,1)),r);eo,_,_,_,ss,rr=geometric_reference(r);sel=eo[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);ref=exact(rr[idx][sel],T);norm=np.linalg.norm(ref);rp=G*(L/2-ss[idx][sel]);v=velocity[sel];ax=v[:,0]*r['cos']+v[:,1]*r['sin'];tr=-v[:,0]*r['sin']+v[:,1]*r['cos'];p=(rho[sel]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;den=RHO*r['timestep_s']*4*r['spacing_m'];flow=[-ledger[-1][0]/den,ledger[-1][1]/den];metrics={'velocity_error':float(np.linalg.norm(ax-ref)/norm),'pressure_error':float(np.linalg.norm(p-rp)/np.linalg.norm(rp)),'transverse_fraction':float(np.linalg.norm(np.column_stack((tr,v[:,2])))/norm),'port_flow_error':[float(abs(x-flux(T))/flux(T)) for x in flow]}
 result={'mode':mode,'true_cap_fractions':true_fractions.tolist(),'cap_fraction_min':float(true_fractions.min()),'cap_fraction_max':float(true_fractions.max()),'cap_below_quarter':int(np.count_nonzero(true_fractions<.25)),'stencil':stencil,'wall_links':wall_links,'wall_fallback':fallback,'steps_requested':r['steps'],'steps_completed':t,'stopped_reason':cause,'peak_mach_including_terminal':peak,'terminal_mach':mach,'completed':cause is None,'initial_mass_kg':initial_mass,'mass_residual_relative':abs(residual)/initial_mass,'expanded_mass_residual_relative':abs(residual-float(np.sum(np.asarray(ledger)[:,3])))/initial_mass,'wall_mass_kg':float(np.sum(np.asarray(ledger)[:,3])),'wall_raw_mass_kg':float(np.sum(np.asarray(ledger)[:,4])),'wall_rest_mass_kg':float(np.sum(np.asarray(ledger)[:,5])),'wall_absolute_accumulated_kg':np.sum(np.abs(np.asarray(ledger)[:,3:6]),axis=0).tolist(),'max_cell_balance_population':max_cell_balance,'max_collision_balance_population':max_collision_balance,'collision_raw_mass_kg':float(np.sum(np.asarray(ledger)[:,6])),'collision_rest_mass_kg':float(np.sum(np.asarray(ledger)[:,7])),'collision_absolute_accumulated_kg':np.sum(np.abs(np.asarray(ledger)[:,[2,6,7]]),axis=0).tolist(),'reference_errors':metrics,'ratios':ratio[outside].tolist(),'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'outputs':{p.name:sha(p) for p in out.glob('*.gz')}};result=clean(result);(out/'report.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,allow_nan=False),flush=True)
if __name__=='__main__':main()
