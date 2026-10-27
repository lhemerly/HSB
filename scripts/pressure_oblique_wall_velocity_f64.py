#!/usr/bin/env python3
"""Experimental f64 oblique-wall pressure-ghost velocity extrapolation."""
import gzip,json,sys,time
from pathlib import Path
import numpy as np
from audit_sparse_pressure_replay import C,O,W

def main():
 if len(sys.argv)!=4:raise SystemExit('usage: pressure_oblique_wall_velocity_f64 CASE unchanged|wall_velocity NEW_DIR')
 source=Path(sys.argv[1]);mode=sys.argv[2];out=Path(sys.argv[3]);assert mode in ('unchanged','wall_velocity');out.mkdir();start=time.monotonic();r=json.loads((source/'report.json').read_text());assert r['n'] in (8,16) and r['policy']=='fractional' and r['mode']=='legacy' and (r['phase_x_h'],r['phase_y_h'])==(.17,-.23) and abs(r['sin']-(2/np.sqrt(13)))<1e-12 and abs(r['cos']-(3/np.sqrt(13)))<1e-12
 idx=np.fromfile(source/'indices.u32','<u4');sources=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');old=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');assert len(old)==len(idx)==len(sources) and len(nodes)==len(fractions)
 nx,ny,_=r['dimensions'];height=r['width_m'];h=r['spacing_m']
 def y(dense):
  x=(dense%nx+.5-nx/2+r['phase_x_h'])*h;z=(dense//nx%ny+.5-ny/2+r['phase_y_h'])*h;return -x*r['sin']+z*r['cos']+height/2
 ghost_y=y(nodes[:,0].astype('f8'));interior_y=y(nodes[:,1].astype('f8'));outside=(ghost_y<0)|(ghost_y>height);assert int(outside.sum())==4 and np.all((interior_y>0)&(interior_y<height))
 signed_ghost=np.where(ghost_y<0,ghost_y,height-ghost_y);signed_inside=np.where(ghost_y<0,interior_y,height-interior_y);ratio=np.ones(len(nodes));ratio[outside]=signed_ghost[outside]/signed_inside[outside];assert np.isfinite(ratio).all() and np.all((ratio[outside]>=-2.)&(ratio[outside]<0))
 applied=ratio if mode=='wall_velocity' else np.ones_like(ratio)
 inv={int(v):i for i,v in enumerate(idx)};boundary=np.array([inv[int(v)] for v in nodes[:,0]],dtype=np.int64);adjacent=np.array([inv[int(v)] for v in nodes[:,1]],dtype=np.int64);mark=np.full(len(idx),-1,dtype=np.int32);mark[boundary]=nodes[:,2].astype(np.int32)-1;inside=np.flatnonzero(mark<0);pull=sources[inside]; h=r['spacing_m'];dt=r['timestep_s'];rho0=r['density_kg_m3'];scale=rho0*(h/dt)**2/3.;mass_scale=rho0*h**3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];tau=.5+3*(r['viscosity_pa_s']/rho0)*dt/h**2;omega=float(np.float32(1/tau));offset=float(np.float32(W.sum()-1.));
 source_cells=pull//19;source_ports=mark[source_cells];transfer_rows,transfer_q=np.where(source_ports>=0);transfer_sources=pull[transfer_rows,transfer_q];transfer_outgoing=inside[transfer_rows]*19+O[transfer_q];transfer_port=source_ports[transfer_rows,transfer_q];
 def mass(v):return float(np.sum(v[inside]+W))*mass_scale
 def equilibrium(delta,u):
  cu=u@C.T;speed=(u*u).sum(axis=1);return W[None,:]*(delta[:,None]+(1+delta[:,None])*(3*cu+4.5*cu**2-1.5*speed[:,None]))
 initial_mass=mass(old);ledger=np.empty((r['steps'],3),dtype='f8');peak=0.;before_final=None;first=None
 for step in range(r['steps']):
  flat=old.ravel();incoming=flat[pull];delta=offset+incoming.sum(axis=1);rho=1.+delta;u=(incoming@C)/rho[:,None];new=incoming-omega*(incoming-equilibrium(delta,u));next_state=np.empty_like(old);next_state[inside]=new;collision=float(np.sum(new-incoming))*mass_scale
  transfer=np.bincount(transfer_port,weights=flat[transfer_sources]-flat[transfer_outgoing],minlength=2)*(-mass_scale);ledger[step,:2]=transfer;ledger[step,2]=collision
  adj=next_state[adjacent];d=offset+adj.sum(axis=1);v=(adj@C)/(1+d)[:,None];ghost=np.where(fractions==1,target,d+(target-d)/fractions);next_state[boundary]=equilibrium(ghost,v*applied[:,None])+adj-equilibrium(d,v)
  if step%64==0 or step+1==r['steps']:
   if not np.isfinite(next_state).all() or np.any(next_state+W<=0):raise RuntimeError('invalid f64 populations')
   moments=next_state@C;dens=1+offset+next_state.sum(axis=1);speed=np.linalg.norm(moments/dens[:,None],axis=1);peak=max(peak,float(np.max(speed)*np.sqrt(3)))
  if step==0:first=next_state.copy()
  if step+1==r['steps']:before_final=old.copy()
  old=next_state
 final_mass=mass(old);residual=final_mass-initial_mass+ledger[:,:2].sum()-ledger[:,2].sum()
 for name,arr in [('one.f64.gz',first),('before-final.f64.gz',before_final),('final.f64.gz',old),('ledger.f64.gz',ledger)]:
  with gzip.open(out/name,'xb',compresslevel=6) as f:f.write(arr.astype('<f8').tobytes())
 report={'schema':'pressure-oblique-wall-velocity-f64-v1','mode':mode,'steps':r['steps'],'wall_nodes':nodes[outside].tolist(),'wall_velocity_ratios':ratio[outside].tolist(),'initial_mass_kg':initial_mass,'final_mass_kg':final_mass,'mass_balance_residual_kg':float(residual),'maximum_sampled_mach':peak,'checked_mach_stride':64,'omega_f32_widened':omega,'offset_f32_widened':offset,'wall_seconds':time.monotonic()-start};(out/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report),flush=True)
if __name__=='__main__':main()
