#!/usr/bin/env python3
"""Wall-anchored convex velocity interpolation for planar research ports."""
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
def main():
 source=Path(sys.argv[1]);mode=sys.argv[2];out=Path(sys.argv[3]);assert mode in ('baseline','convex','wall');out.mkdir();start=time.monotonic();r,base,pull,nodes,frac,boundary,adjacent,inside,ratio,outside=reduced(source);assert (r['n'],r['steps']) in ((8,91),(16,363),(16,726),(16,1452));idx=np.fromfile(source/'indices.u32','<u4');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');n=len(base);assert len(initial)==4*n and all(np.array_equal(initial[:n],initial[z*n:(z+1)*n]) for z in range(4));_,original,_=operators(r,pull,nodes,frac,boundary,adjacent,inside,np.ones_like(ratio));offset=float(np.float32(W.sum()-1.));mass_scale=r['density_kg_m3']*r['spacing_m']**3
 def eq(delta,u):
  cu=u@C.T;v=(u*u).sum(axis=1);return W[None,:]*(delta[:,None]+(1+delta[:,None])*(3*cu+4.5*cu*cu-1.5*v[:,None]))
 nx,ny,_=r['dimensions'];h=r['spacing_m']
 # Physical y is an irrelevant constant: coordinates are normalized by h.
 xy=np.column_stack((base%nx,base//nx%ny)).astype('i8')
 tangent=-xy[:,0]*r['sin']+xy[:,1]*r['cos']
 stencil=[]
 origin=-(.5-nx/2+r['phase_x_h'])*r['sin']+(.5-ny/2+r['phase_y_h'])*r['cos']+H/(2*h)
 wall_lo=-origin;wall_hi=H/h-origin
 for b in boundary:
  delta=xy[inside]-xy[b];dist=(delta*delta).sum(axis=1);candidates=inside[dist<=9]
  assert len(candidates)>0
  target=tangent[b]
  if mode=='wall':
   rows=[(int(i),float(tangent[i]),1,int(((xy[i]-xy[b])**2).sum()),int(base[i])) for i in candidates]
   rows += [(-1,wall_lo,0,0,-1),(-2,wall_hi,0,0,-2)]
   if target<=wall_lo:pair=[-1,-1];weights=[1.,0.]
   elif target>=wall_hi:pair=[-2,-2];weights=[1.,0.]
   else:
    lower=[v for v in rows if v[1]<=target];upper=[v for v in rows if v[1]>=target]
    choose=lambda xs:min(xs,key=lambda v:(abs(v[1]-target),v[2],v[3],v[4]))
    a,bhi=choose(lower),choose(upper);span=bhi[1]-a[1]
    f=0. if span==0 else (target-a[1])/span;assert 0<=f<=1
    pair=[a[0],bhi[0]];weights=[1-f,f]
  else:
   below=[int(i) for i in candidates if tangent[i]<=target];above=[int(i) for i in candidates if tangent[i]>=target]
   def choice(items):return min(items,key=lambda i:(abs(float(tangent[i]-target)),int(((xy[i]-xy[b])**2).sum()),int(base[i])))
   if not below or not above:
    pick=choice(below or above);pair=[pick,pick];weights=[1.,0.]
   else:
    lo,hi=choice(below),choice(above);span=float(tangent[hi]-tangent[lo])
    if span==0:pair=[lo,lo];weights=[1.,0.]
    else:
     a=float((target-tangent[lo])/span);assert 0<=a<=1;pair=[lo,hi];weights=[1-a,a]
  stencil.append({'ghost':int(base[b]),'neighbors':[int(base[i]) if i>=0 else i for i in pair],'weights':weights,'candidates':len(candidates)})
 select=np.array([[np.searchsorted(base,j) if j>=0 else 0 for j in x['neighbors']] for x in stencil]);weight=np.array([x['weights'] for x in stencil]);active=np.array([[j>=0 for j in x['neighbors']] for x in stencil]);assert np.all(weight>=0) and np.allclose(weight.sum(axis=1),1,atol=1e-15)
 marks=np.full(n,-1,dtype=int);marks[boundary]=nodes[:,2].astype(int)-1;incoming=pull[inside];source_ports=marks[incoming//19];rows,q=np.where(source_ports>=0);transfer_sources=incoming[rows,q];transfer_outgoing=inside[rows]*19+O[q];transfer_port=source_ports[rows,q]
 mass=lambda s:float(np.sum(s[inside]+W)*mass_scale*4);state=initial[:n].copy();initial_mass=mass(state);ledger=[];first=None;before=None;peak=0.;cause=None
 for t in range(1,r['steps']+1):
  before=state;flat=before.ravel();stream=flat[incoming];state=original(flat).reshape(-1,19)
  if mode in ('convex','wall'):
   adj=state[adjacent];d=offset+adj.sum(axis=1);u=(adj@C)/(1+d)[:,None];scale=r['density_kg_m3']*(h/r['timestep_s'])**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];ghost=np.where(frac==1,target,d+(target-d)/frac)
   sample=state[select];sample_delta=offset+sample.sum(axis=2);sample_velocity=(sample@C)/(1+sample_delta)[:,:,None];desired=(sample_velocity*weight[:,:,None]*active[:,:,None]).sum(axis=1);state[boundary]+=eq(ghost,desired)-eq(ghost,u)
  collision=float(np.sum(state[inside]-stream)*mass_scale*4);transfer=np.bincount(transfer_port,weights=flat[transfer_sources]-flat[transfer_outgoing],minlength=2)*(-mass_scale*4);ledger.append([*transfer,collision])
  if t==1:first=state.copy()
  finite=bool(np.isfinite(state).all());positive=bool(finite and np.all(state+W>0));density=1+offset+state.sum(axis=1);u=(state@C)/density[:,None] if finite and np.all(density!=0) else np.full((n,3),np.nan);mach=float(np.max(np.linalg.norm(u,axis=1))*np.sqrt(3)) if np.isfinite(u).all() else None
  if mach is not None:peak=max(peak,mach)
  if not finite or not positive or mach is None or mach>.15:
   cause='nonfinite' if not finite or mach is None else ('nonpositive' if not positive else 'mach');break
 for name,value in [('first',first),('before',before),('terminal',state),('ledger',np.asarray(ledger))]:save(out/(name+'.f64.gz'),value)
 metrics=None;final_mass=mass(state);residual=final_mass-initial_mass+float(np.sum(np.asarray(ledger)[:,:2]))-float(np.sum(np.asarray(ledger)[:,2]))
 if cause is None:
  rho,velocity=field(np.tile(state,(4,1)),r);eo,_,_,_,ss,rr=geometric_reference(r);sel=eo[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);ref=exact(rr[idx][sel],T);norm=np.linalg.norm(ref);rp=G*(L/2-ss[idx][sel]);v=velocity[sel];ax=v[:,0]*r['cos']+v[:,1]*r['sin'];tr=-v[:,0]*r['sin']+v[:,1]*r['cos'];p=(rho[sel]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;den=RHO*r['timestep_s']*4*r['spacing_m'];flow=[-ledger[-1][0]/den,ledger[-1][1]/den];metrics={'velocity_error':float(np.linalg.norm(ax-ref)/norm),'pressure_error':float(np.linalg.norm(p-rp)/np.linalg.norm(rp)),'transverse_fraction':float(np.linalg.norm(np.column_stack((tr,v[:,2])))/norm),'port_flow_error':[float(abs(x-flux(T))/flux(T)) for x in flow]}
 result={'mode':mode,'stencil':stencil,'steps_requested':r['steps'],'steps_completed':t,'stopped_reason':cause,'peak_mach_including_terminal':peak,'terminal_mach':mach,'completed':cause is None,'initial_mass_kg':initial_mass,'mass_residual_relative':abs(residual)/initial_mass,'reference_errors':metrics,'ratios':ratio[outside].tolist(),'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'outputs':{p.name:sha(p) for p in out.glob('*.gz')}};(out/'report.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result),flush=True)
if __name__=='__main__':main()
