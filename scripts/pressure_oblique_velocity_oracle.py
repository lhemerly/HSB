#!/usr/bin/env python3
"""Manufactured transient velocity at pressure ghosts; never a general solver."""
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
 source=Path(sys.argv[1]);mode=sys.argv[2];out=Path(sys.argv[3]);assert mode in ('baseline','oracle');out.mkdir();start=time.monotonic();r,base,pull,nodes,frac,boundary,adjacent,inside,ratio,outside=reduced(source);assert (r['n'],r['steps']) in ((8,91),(16,363),(16,726),(16,1452));idx=np.fromfile(source/'indices.u32','<u4');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');n=len(base);assert len(initial)==4*n and all(np.array_equal(initial[:n],initial[z*n:(z+1)*n]) for z in range(4));_,original,_=operators(r,pull,nodes,frac,boundary,adjacent,inside,np.ones_like(ratio));offset=float(np.float32(W.sum()-1.));mass_scale=r['density_kg_m3']*r['spacing_m']**3
 def eq(delta,u):
  cu=u@C.T;v=(u*u).sum(axis=1);return W[None,:]*(delta[:,None]+(1+delta[:,None])*(3*cu+4.5*cu*cu-1.5*v[:,None]))
 nx,ny,_=r['dimensions'];h=r['spacing_m'];gx=(nodes[:,0]%nx+.5-nx/2+r['phase_x_h'])*h;gy=(nodes[:,0]//nx%ny+.5-ny/2+r['phase_y_h'])*h;raw=-gx*r['sin']+gy*r['cos']+H/2;reflected=np.where(raw<0,-raw,np.where(raw>H,2*H-raw,raw));sign=np.where((raw<0)|(raw>H),-1.,1.);assert np.all((reflected>=0)&(reflected<=H));oracle=None
 if mode=='oracle':
  harmonics=np.arange(1,4000,2,dtype=float);times=np.arange(1,r['steps']+1,dtype=float)*r['timestep_s'];spatial=np.sin(np.outer(reflected/H,harmonics)*np.pi)/harmonics**3;decay=np.exp(-np.outer(times,(MU/RHO)*(harmonics*np.pi/H)**2));steady=G*reflected*(H-reflected)/(2*MU);profile=(steady[None,:]-4*G*H**2/(MU*np.pi**3)*(decay@spatial.T))*sign[None,:];oracle=profile*(r['timestep_s']/h)
 marks=np.full(n,-1,dtype=int);marks[boundary]=nodes[:,2].astype(int)-1;incoming=pull[inside];source_ports=marks[incoming//19];rows,q=np.where(source_ports>=0);transfer_sources=incoming[rows,q];transfer_outgoing=inside[rows]*19+O[q];transfer_port=source_ports[rows,q]
 mass=lambda s:float(np.sum(s[inside]+W)*mass_scale*4);state=initial[:n].copy();initial_mass=mass(state);ledger=[];first=None;before=None;peak=0.;cause=None
 for t in range(1,r['steps']+1):
  before=state;flat=before.ravel();stream=flat[incoming];state=original(flat).reshape(-1,19)
  if mode=='oracle':
   adj=state[adjacent];d=offset+adj.sum(axis=1);u=(adj@C)/(1+d)[:,None];scale=r['density_kg_m3']*(h/r['timestep_s'])**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];ghost=np.where(frac==1,target,d+(target-d)/frac);desired=np.column_stack((oracle[t-1]*r['cos'],oracle[t-1]*r['sin'],np.zeros(len(nodes))));state[boundary]+=eq(ghost,desired)-eq(ghost,u)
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
 result={'mode':mode,'oracle_coordinates_m':raw.tolist(),'reflected_coordinates_m':reflected.tolist(),'steps_requested':r['steps'],'steps_completed':t,'stopped_reason':cause,'peak_mach_including_terminal':peak,'terminal_mach':mach,'completed':cause is None,'initial_mass_kg':initial_mass,'mass_residual_relative':abs(residual)/initial_mass,'reference_errors':metrics,'ratios':ratio[outside].tolist(),'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'outputs':{p.name:sha(p) for p in out.glob('*.gz')}};(out/'report.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result),flush=True)
if __name__=='__main__':main()
