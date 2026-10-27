#!/usr/bin/env python3
"""Paired unchanged/wall-aware f64 evolution on three local cells."""
import gzip,json,math,sys,time
from pathlib import Path
import numpy as np
from audit_sparse_pressure_replay import C,W

def main():
 if len(sys.argv)!=5:raise SystemExit('usage: pressure_oblique_local_growth CASE MACH_STEP INVALID_STEP NEW_DIR')
 source=Path(sys.argv[1]);mach_step=int(sys.argv[2]);invalid_step=int(sys.argv[3]);out=Path(sys.argv[4]);out.mkdir();start=time.monotonic();r=json.loads((source/'report.json').read_text());assert r['n']==16 and (r['steps'],mach_step,invalid_step) in ((726,195,200),(1452,143,144)) and (r['phase_x_h'],r['phase_y_h'])==(.17,-.23)
 idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);frac=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');inv={int(v):i for i,v in enumerate(idx)};boundary=np.array([inv[int(v)] for v in nodes[:,0]]);adjacent=np.array([inv[int(v)] for v in nodes[:,1]]);mark=np.ones(len(idx),dtype=bool);mark[boundary]=False;inside=np.flatnonzero(mark);pull=src[inside]
 nx,ny,_=r['dimensions'];h=r['spacing_m'];height=r['width_m'];coord=lambda d:-(d%nx+.5-nx/2+r['phase_x_h'])*h*r['sin']+(d//nx%ny+.5-ny/2+r['phase_y_h'])*h*r['cos']+height/2;gy=coord(nodes[:,0].astype('f8'));iy=coord(nodes[:,1].astype('f8'));outside=(gy<0)|(gy>height);assert int(outside.sum())==4
 dg=np.where(gy<0,gy,height-gy);di=np.where(gy<0,iy,height-iy);ratio=np.ones(len(nodes));ratio[outside]=dg[outside]/di[outside];assert np.all((di[outside]>0)&(ratio[outside]>=-2)&(ratio[outside]<0))
 scaled=nodes[outside];representative=scaled[np.argmin(scaled[:,0])];assert tuple(map(int,representative))==(1210,1211,1);same=nodes[(nodes[:,1]==representative[1])&(nodes[:,0]!=representative[0])];assert len(same)==1 and int(same[0,0])==1139;targets=[int(representative[0]),int(representative[1]),int(same[0,0])];tp=np.array([inv[x] for x in targets]);offset=float(np.float32(W.sum()-1.));dt=r['timestep_s'];scale=r['density_kg_m3']*(h/dt)**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];tau=.5+3*(r['viscosity_pa_s']/r['density_kg_m3'])*dt/h**2;omega=float(np.float32(1/tau))
 def eq(delta,u):
  cu=u@C.T;speed=(u*u).sum(axis=1);return W[None,:]*(delta[:,None]+(1+delta[:,None])*(3*cu+4.5*cu**2-1.5*speed[:,None]))
 def step(old,applied):
  incoming=old.ravel()[pull];delta=offset+incoming.sum(axis=1);u=(incoming@C)/(1+delta)[:,None];new=np.empty_like(old);new[inside]=incoming-omega*(incoming-eq(delta,u));a=new[adjacent];d=offset+a.sum(axis=1);v=(a@C)/(1+d)[:,None];ghost=np.where(frac==1,target,d+(target-d)/frac);new[boundary]=eq(ghost,v*applied[:,None])+a-eq(d,v);return new
 def local(state):
  g=state[tp];density=1+offset+g.sum(axis=1);u=(g@C)/density[:,None];return {'density':density.tolist(),'velocity_lattice':u.tolist()}
 baseline=initial.copy();candidate=initial.copy();trace=[];snapshots={};initial_ok=bool(np.isfinite(initial).all() and np.all(initial+W>0));assert initial_ok
 for t in range(1,invalid_step+1):
  baseline_next=step(baseline,np.ones(len(nodes)));candidate_next=step(candidate,ratio)
  assert np.isfinite(baseline_next).all() and np.all(baseline_next+W>0)
  valid=bool(np.isfinite(candidate_next).all() and np.all(candidate_next+W>0));assert valid if t<invalid_step else not valid
  b=local(baseline_next);c=local(candidate_next);difference=np.asarray(c['velocity_lattice'])-np.asarray(b['velocity_lattice']);trace.append({'step':t,'baseline':b,'candidate':c,'velocity_difference_norm_lattice':float(np.linalg.norm(difference)),'candidate_positive':valid})
  if t==mach_step-1:snapshots['baseline-before-mach']=baseline_next.copy();snapshots['candidate-before-mach']=candidate_next.copy()
  if t==mach_step:snapshots['baseline-mach']=baseline_next.copy();snapshots['candidate-mach']=candidate_next.copy()
  if t==invalid_step-1:snapshots['candidate-before-invalid']=candidate_next.copy()
  if t==invalid_step:snapshots['candidate-invalid']=candidate_next.copy();snapshots['baseline-invalid']=baseline_next.copy()
  baseline=baseline_next;candidate=candidate_next
 assert len(snapshots)==7
 window=[x for x in trace if mach_step-40<=x['step']<mach_step];assert len(window)==40;values=np.array([x['velocity_difference_norm_lattice'] for x in window]);fit=None
 if np.all(np.isfinite(values)) and np.all(values>0):
  xx=np.arange(len(values),dtype='f8');yy=np.log(values);coef=np.linalg.lstsq(np.column_stack((np.ones_like(xx),xx)),yy,rcond=None)[0];prediction=coef[0]+coef[1]*xx;den=float(np.sum((yy-yy.mean())**2));fit={'steps':[window[0]['step'],window[-1]['step']],'multiplier_per_step':float(np.exp(coef[1])),'log_fit_r2':float(1-np.sum((yy-prediction)**2)/den) if den else None}
 for name,arr in snapshots.items():
  with gzip.open(out/(name+'.f64.gz'),'xb',compresslevel=6) as f:f.write(arr.astype('<f8').tobytes())
 with gzip.open(out/'trace.json.gz','xt',compresslevel=6) as f:json.dump(trace,f,allow_nan=False,separators=(',',':'))
 report={'schema':'pressure-oblique-local-growth-v1','mach_step':mach_step,'invalid_step':invalid_step,'targets_dense':targets,'scaled_ghosts':nodes[outside].tolist(),'wall_velocity_ratios':ratio[outside].tolist(),'fit':fit,'wall_seconds':time.monotonic()-start};(out/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report),flush=True)
if __name__=='__main__':main()
