#!/usr/bin/env python3
"""Record every-step validity through the previously sampled failure."""
import gzip,json,sys,time
from pathlib import Path
import numpy as np
from audit_sparse_pressure_replay import C,O,W

def main():
 if len(sys.argv)!=4:raise SystemExit('usage: pressure_oblique_every_step CASE TARGET_STEP NEW_DIR')
 source=Path(sys.argv[1]);target_step=int(sys.argv[2]);mode='wall_velocity';out=Path(sys.argv[3]);out.mkdir();start=time.monotonic();r=json.loads((source/'report.json').read_text());assert r['n']==16 and (r['steps'],target_step) in ((726,257),(1452,193)) and r['policy']=='fractional' and r['mode']=='legacy' and (r['phase_x_h'],r['phase_y_h'])==(.17,-.23) and abs(r['sin']-(2/np.sqrt(13)))<1e-12 and abs(r['cos']-(3/np.sqrt(13)))<1e-12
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
 assert np.isfinite(old).all() and np.all(old+W>0)
 initial_mass=mass(old);ledger=np.empty((target_step,3),dtype='f8');trace=[];first_invalid=None;first_before=None;first_after=None;first_mach=None;first_mach_state=None
 for step in range(target_step):
  flat=old.ravel();incoming=flat[pull];delta=offset+incoming.sum(axis=1);rho=1.+delta;u=(incoming@C)/rho[:,None];new=incoming-omega*(incoming-equilibrium(delta,u));next_state=np.empty_like(old);next_state[inside]=new;collision=float(np.sum(new-incoming))*mass_scale
  transfer=np.bincount(transfer_port,weights=flat[transfer_sources]-flat[transfer_outgoing],minlength=2)*(-mass_scale);ledger[step,:2]=transfer;ledger[step,2]=collision
  adj=next_state[adjacent];d=offset+adj.sum(axis=1);v=(adj@C)/(1+d)[:,None];ghost=np.where(fractions==1,target,d+(target-d)/fractions);next_state[boundary]=equilibrium(ghost,v*applied[:,None])+adj-equilibrium(d,v)
  population=next_state+W;bad=~np.isfinite(next_state)|(population<=0);nonfinite=int(np.count_nonzero(~np.isfinite(next_state)));nonpositive=int(np.count_nonzero(np.isfinite(population)&(population<=0)));dens=1+offset+next_state.sum(axis=1);valid=np.isfinite(dens)&(dens>0)&np.isfinite(next_state).all(axis=1);speed=np.full(len(idx),np.nan);speed[valid]=np.linalg.norm((next_state[valid]@C)/dens[valid,None],axis=1)*np.sqrt(3);mach=float(np.nanmax(speed)) if np.isfinite(speed).any() else None;trace.append({'step':step+1,'nonfinite':nonfinite,'nonpositive':nonpositive,'maximum_mach_positive_density':mach})
  if first_mach is None and mach is not None and mach>.15:
   m=int(np.nanargmax(speed));first_mach={'step':step+1,'maximum_mach':mach,'dense_cell':int(idx[m]),'is_pressure_ghost':bool(mark[m]>=0),'is_scaled_ghost':bool(int(idx[m]) in set(nodes[outside,0].tolist()))};first_mach_state=next_state.copy()
  if first_invalid is None and bad.any():
   row,q=map(int,np.argwhere(bad)[0]);first_invalid={'step':step+1,'dense_cell':int(idx[row]),'direction':q,'is_pressure_ghost':bool(mark[row]>=0),'is_scaled_ghost':bool(int(idx[row]) in set(nodes[outside,0].tolist())),'population':float(population[row,q]) if np.isfinite(population[row,q]) else None,'nonfinite':nonfinite,'nonpositive':nonpositive};first_before=old.copy();first_after=next_state.copy()
  old=next_state
 assert first_invalid is not None and first_before is not None and first_after is not None and first_mach_state is not None and bad.any()
 for name,arr in [('first-before.f64.gz',first_before),('first-invalid.f64.gz',first_after),('first-mach.f64.gz',first_mach_state),('sampled-invalid.f64.gz',old),('ledger.f64.gz',ledger)]:
  with gzip.open(out/name,'xb',compresslevel=6) as f:f.write(arr.astype('<f8').tobytes())
 with gzip.open(out/'trace.json.gz','xt',compresslevel=6) as f:json.dump(trace,f,allow_nan=False,separators=(',',':'))
 report={'schema':'pressure-oblique-every-step-v1','status':'completed_to_saved_invalid_sample','target_step':target_step,'first_invalid':first_invalid,'first_mach_over_0_15':first_mach,'wall_nodes':nodes[outside].tolist(),'wall_velocity_ratios':ratio[outside].tolist(),'wall_seconds':time.monotonic()-start};(out/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report),flush=True)
if __name__=='__main__':main()
