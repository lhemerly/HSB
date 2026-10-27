#!/usr/bin/env python3
"""Deterministic Arnoldi for an analytic z-invariant pressure-ghost Jacobian."""
import gzip,json,math,sys,time
from pathlib import Path
import numpy as np
from audit_sparse_pressure_replay import C,W

def reduced(source):
 r=json.loads((source/'report.json').read_text());idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');nx,ny,nz=r['dimensions'];plane=nx*ny;assert nz==4
 base=idx[idx<plane];assert len(idx)==len(base)*nz
 for z in range(nz):assert np.array_equal(idx[(idx//plane)==z],base+z*plane)
 lookup={int(v):i for i,v in enumerate(base)};source0=None;node0=None
 for z in range(nz):
  positions=np.flatnonzero(idx//plane==z);raw=src[positions];dense=idx[raw//19]%plane;directions=raw%19;description=np.stack((dense,directions),axis=-1)
  if source0 is None:source0=description
  else:assert np.array_equal(description,source0)
  rows=np.flatnonzero(nodes[:,0]//plane==z);group=nodes[rows].copy();group[:,0]%=plane;group[:,1]%=plane;description_nodes=np.column_stack((group,fractions[rows]))
  if node0 is None:node0=description_nodes
  else:assert np.array_equal(description_nodes,node0)
 pull=np.empty(source0.shape[:2],dtype='u4')
 for k in range(len(base)):
  for q in range(19):pull[k,q]=lookup[int(source0[k,q,0])]*19+int(source0[k,q,1])
 nodes2=node0[:,:3].astype('u4');f=node0[:,3];inv={int(v):i for i,v in enumerate(base)};boundary=np.array([inv[int(d)] for d in nodes2[:,0]]);adjacent=np.array([inv[int(d)] for d in nodes2[:,1]]);mask=np.ones(len(base),dtype=bool);mask[boundary]=False;inside=np.flatnonzero(mask)
 h=r['spacing_m'];height=r['width_m'];phase_x=r['phase_x_h'];phase_y=r['phase_y_h']
 def transverse(d):
  x=(d%nx+.5-nx/2+phase_x)*h;y=(d//nx%ny+.5-ny/2+phase_y)*h;return -x*r['sin']+y*r['cos']+height/2
 g=transverse(nodes2[:,0].astype('f8'));i=transverse(nodes2[:,1].astype('f8'));outside=(g<0)|(g>height);dg=np.where(g<0,g,height-g);di=np.where(g<0,i,height-i);k=np.ones(len(nodes2));k[outside]=dg[outside]/di[outside];assert outside.sum()==1 and np.all((k[outside]>=-2)&(k[outside]<0))
 return r,base,pull,nodes2,f,boundary,adjacent,inside,k,outside

def operators(r,pull,nodes,f,boundary,adjacent,inside,k):
 dt=r['timestep_s'];h=r['spacing_m'];rho=r['density_kg_m3'];tau=.5+3*(r['viscosity_pa_s']/rho)*dt/h**2;omega=float(np.float32(1/tau));offset=float(np.float32(W.sum()-1.));scale=rho*(h/dt)**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];da0=offset+omega*offset*float(W.sum());dg0=np.where(f==1,target,da0+(target-da0)/f);moment_factor=k*(1+dg0)/(1+da0)-1;N=len(pull)
 def linear(v):
  x=v.reshape(N,19);stream=x.ravel()[pull[inside]];d=stream.sum(axis=1);mom=stream@C;out=np.empty_like(x);out[inside]=(1-omega)*stream+omega*W[None,:]*(d[:,None]+3*(mom@C.T));a=out[adjacent];d=a.sum(axis=1);mom=a@C;out[boundary]=a+W[None,:]*(-d[:,None]/f[:,None]+3*moment_factor[:,None]*(mom@C.T));return out.reshape(-1)
 def equilibrium(delta,u):
  cu=u@C.T;speed=(u*u).sum(axis=1);return W[None,:]*(delta[:,None]+(1+delta[:,None])*(3*cu+4.5*cu*cu-1.5*speed[:,None]))
 def nonlinear(v):
  x=v.reshape(N,19);stream=x.ravel()[pull[inside]];delta=offset+stream.sum(axis=1);u=(stream@C)/(1+delta)[:,None];out=np.empty_like(x);out[inside]=stream-omega*(stream-equilibrium(delta,u));a=out[adjacent];d=offset+a.sum(axis=1);v=(a@C)/(1+d)[:,None];ghost=np.where(f==1,target,d+(target-d)/f);out[boundary]=equilibrium(ghost,v*k[:,None])+a-equilibrium(d,v);return out.reshape(-1)
 return linear,nonlinear,omega

def arnoldi(linear,n,seed):
 rng=np.random.default_rng(seed);start=rng.normal(size=n);start/=np.linalg.norm(start);candidates=[];work=[]
 for cycle in range(3):
  m=120;V=np.empty((n,m+1),dtype='f8',order='F');H=np.zeros((m+1,m),dtype='f8');V[:,0]=start;used=m
  for j in range(m):
   w=linear(V[:,j])
   for _ in range(2):
    projection=V[:,:j+1].T@w;H[:j+1,j]+=projection;w-=V[:,:j+1]@projection
   H[j+1,j]=np.linalg.norm(w)
   if H[j+1,j]<1e-14:used=j+1;break
   V[:,j+1]=w/H[j+1,j]
  eig,vec=np.linalg.eig(H[:used,:used]);order=np.argsort(-abs(eig));cycle_rows=[];vectors=[]
  for rank in order[:min(8,len(order))]:
   v=V[:,:used]@vec[:,rank];v=v/np.linalg.norm(v);z=eig[rank];res=float(np.linalg.norm(linear(v)-z*v));row={'real':float(z.real),'imag':float(z.imag),'magnitude':float(abs(z)),'residual':res,'verified':bool(res<=1e-7)};cycle_rows.append(row);vectors.append(v)
  work.append({'cycle':cycle,'basis_used':used,'leading':cycle_rows});candidates.extend((row,v) for row,v in zip(cycle_rows,vectors))
  verified=[(row,v) for row,v in zip(cycle_rows,vectors) if row['verified'] and row['magnitude']>1.0001]
  if verified:break
  top=vectors[0];a=top.real;b=top.imag;start=a if np.linalg.norm(a)>=np.linalg.norm(b) else b;start=start/np.linalg.norm(start)
 verified=[(row,v) for row,v in candidates if row['verified']];chosen=max(verified,key=lambda x:x[0]['magnitude']) if verified else None
 return chosen,work

def main():
 if len(sys.argv)!=4:raise SystemExit('usage: pressure_oblique_linearized_mode CASE unchanged|wall_velocity NEW_DIR')
 source=Path(sys.argv[1]);mode=sys.argv[2];out=Path(sys.argv[3]);assert mode in ('unchanged','wall_velocity');out.mkdir();start=time.monotonic();r,base,pull,nodes,f,boundary,adjacent,inside,ratio,outside=reduced(source);assert r['n']==16 and r['steps'] in (726,1452)
 k=ratio if mode=='wall_velocity' else np.ones_like(ratio);linear,nonlinear,omega=operators(r,pull,nodes,f,boundary,adjacent,inside,k);n=len(base)*19;rng=np.random.default_rng(1731);v=rng.normal(size=n);v/=np.linalg.norm(v);jv=linear(v);fd={}
 for eps in (1e-5,5e-6):
  numerical=(nonlinear(eps*v)-nonlinear(-eps*v))/(2*eps);error=float(np.linalg.norm(numerical-jv)/np.linalg.norm(jv));fd[str(eps)]=error
 chosen,work=arnoldi(linear,n,1781);mode_row=None
 if chosen is not None:
  mode_row,vector=chosen;raw=np.stack((vector.real,vector.imag),axis=1).astype('<f8')
  with gzip.open(out/'eigenvector.f64.gz','xb',compresslevel=6) as f:f.write(raw.tobytes())
 result={'schema':'pressure-oblique-linearized-mode-v1','mode':mode,'steps':r['steps'],'subspace':'z_invariant','planar_cells':len(base),'dimension':n,'pressure_nodes':len(nodes),'scaled_ghost_count':int(outside.sum()) if mode=='wall_velocity' else 0,'geometry_wall_ratio':ratio[outside].tolist(),'omega_f32_widened':omega,'fd_relative_errors':fd,'fd_passed':all(x<=1e-6 for x in fd.values()),'selected_mode':mode_row,'verified_amplifying_mode':bool(mode_row is not None and mode_row['verified'] and mode_row['magnitude']>1.0001),'arnoldi':work,'wall_s':time.monotonic()-start};(out/'report.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'mode':mode,'steps':r['steps'],'fd':fd,'selected_mode':mode_row,'wall_s':result['wall_s']}),flush=True)
if __name__=='__main__':main()
