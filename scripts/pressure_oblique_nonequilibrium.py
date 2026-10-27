#!/usr/bin/env python3
"""Research-only pressure-ghost nonequilibrium attenuation on saved planar cases."""
import gzip,json,resource,sys,time
from pathlib import Path
import numpy as np
from pressure_oblique_linearized_mode import reduced,operators
from audit_sparse_pressure_replay import C,O,W
from audit_sparse_pressure_vulkan import field
from audit_fractional_angle_holdout import geometric_reference,exact,flux,L,RHO,G,T
from run_pressure_oblique_blend_diagnostic import sha

def save(p,a):
 with gzip.open(p,'xb',compresslevel=6) as f:f.write(np.asarray(a,dtype='<f8').tobytes())
def main():
 source=Path(sys.argv[1]);beta=float(sys.argv[2]);out=Path(sys.argv[3]);assert beta in (0,.5,1);out.mkdir();start=time.monotonic();r,base,pull,nodes,frac,boundary,adjacent,inside,ratio,outside=reduced(source);assert (r['n'],r['steps']) in ((8,91),(16,363),(16,726),(16,1452));idx=np.fromfile(source/'indices.u32','<u4');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');n=len(base);assert len(initial)==4*n and all(np.array_equal(initial[:n],initial[z*n:(z+1)*n]) for z in range(4));_,original,_=operators(r,pull,nodes,frac,boundary,adjacent,inside,ratio);offset=float(np.float32(W.sum()-1.));mass_scale=r['density_kg_m3']*r['spacing_m']**3
 def eq(delta,u):
  cu=u@C.T;v=(u*u).sum(axis=1);return W[None,:]*(delta[:,None]+(1+delta[:,None])*(3*cu+4.5*cu*cu-1.5*v[:,None]))
 marks=np.full(n,-1,dtype=int);marks[boundary]=nodes[:,2].astype(int)-1;incoming=pull[inside];source_ports=marks[incoming//19];rows,q=np.where(source_ports>=0);transfer_sources=incoming[rows,q];transfer_outgoing=inside[rows]*19+O[q];transfer_port=source_ports[rows,q]
 mass=lambda s:float(np.sum(s[inside]+W)*mass_scale*4);state=initial[:n].copy();initial_mass=mass(state);ledger=[];first=None;before=None;peak=0.;cause=None
 for t in range(1,r['steps']+1):
  before=state;flat=before.ravel();stream=flat[incoming];state=original(flat).reshape(-1,19)
  if beta!=1:
   adj=state[adjacent[outside]];d=offset+adj.sum(axis=1);u=(adj@C)/(1+d)[:,None];state[boundary[outside]]+=(beta-1)*(adj-eq(d,u))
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
 result={'beta':beta,'steps_requested':r['steps'],'steps_completed':t,'stopped_reason':cause,'peak_mach_including_terminal':peak,'terminal_mach':mach,'completed':cause is None,'initial_mass_kg':initial_mass,'mass_residual_relative':abs(residual)/initial_mass,'reference_errors':metrics,'ratios':ratio[outside].tolist(),'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'outputs':{p.name:sha(p) for p in out.glob('*.gz')}};(out/'report.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result),flush=True)
if __name__=='__main__':main()
