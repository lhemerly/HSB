#!/usr/bin/env python3
"""Fixed wall-velocity-strength diagnostic; intermediate strengths violate no-slip."""
import gzip,hashlib,json,resource,sys,time
from pathlib import Path
import numpy as np
from pressure_oblique_linearized_mode import reduced,operators
from audit_sparse_pressure_replay import C,W
from audit_sparse_pressure_vulkan import field
from audit_fractional_angle_holdout import geometric_reference,exact,L,RHO,G,T

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def save(p,a):
 with gzip.open(p,'xb',compresslevel=6) as f:f.write(np.asarray(a,dtype='<f8').tobytes())
def main():
 if len(sys.argv)!=4:raise SystemExit('usage: diagnostic SOURCE ALPHA NEW_DIR')
 source=Path(sys.argv[1]);alpha=float(sys.argv[2]);out=Path(sys.argv[3]);assert alpha in (0,.25,.5,.75,1);out.mkdir();start=time.monotonic();r,base,pull,nodes,frac,boundary,adjacent,inside,ratio,outside=reduced(source);assert r['n']==16 and r['steps'] in (363,726,1452)
 idx=np.fromfile(source/'indices.u32','<u4');init=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');n=len(base);assert len(init)==4*n and all(np.array_equal(init[:n],init[z*n:(z+1)*n]) for z in range(4));applied=1+alpha*(ratio-1);_,step,_=operators(r,pull,nodes,frac,boundary,adjacent,inside,applied);offset=float(np.float32(W.sum()-1.));state=init[:n].copy();before=None;first=None;peak=0.;cause=None
 for t in range(1,r['steps']+1):
  before=state;state=step(state.ravel()).reshape(-1,19)
  if t==1:first=state.copy()
  finite=bool(np.isfinite(state).all());positive=bool(finite and np.all(state+W>0));density=1+offset+state.sum(axis=1);u=(state@C)/density[:,None] if finite and np.all(density!=0) else np.full((n,3),np.nan);mach=float(np.max(np.linalg.norm(u,axis=1))*np.sqrt(3)) if np.isfinite(u).all() else None
  if mach is not None:peak=max(peak,mach)
  if not finite or not positive or mach is None or mach>.15:
   cause='nonfinite' if not finite or mach is None else ('nonpositive' if not positive else 'mach');break
 assert first is not None and before is not None
 save(out/'first.f64.gz',first);save(out/'before.f64.gz',before);save(out/'terminal.f64.gz',state)
 metrics=None;wall=None
 if cause is None:
  full=np.tile(state,(4,1));rho,velocity=field(full,r);eo,_,_,_,ss,rr=geometric_reference(r);sel=eo[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);ref=exact(rr[idx][sel],T);norm=np.linalg.norm(ref);rp=G*(L/2-ss[idx][sel]);v=velocity[sel];ax=v[:,0]*r['cos']+v[:,1]*r['sin'];tr=-v[:,0]*r['sin']+v[:,1]*r['cos'];p=(rho[sel]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;metrics={'velocity_error':float(np.linalg.norm(ax-ref)/norm),'pressure_error':float(np.linalg.norm(p-rp)/np.linalg.norm(rp)),'transverse_fraction':float(np.linalg.norm(np.column_stack((tr,v[:,2])))/norm)}
  x=state[adjacent[outside]];d=1+offset+x.sum(axis=1);vi=(x@C)/d[:,None];ghost=state[boundary[outside]];dg=1+offset+ghost.sum(axis=1);vg=(ghost@C)/dg[:,None];weight=1/(1-ratio[outside]);wall=float(np.max(np.linalg.norm((1-weight[:,None])*vi+weight[:,None]*vg,axis=1)))
 result={'alpha':alpha,'steps_requested':r['steps'],'steps_completed':t,'stopped_reason':cause,'peak_mach_including_terminal':peak,'terminal_mach':mach,'completed':cause is None,'wall_residual_lattice':wall,'reference_errors':metrics,'ratios':ratio[outside].tolist(),'applied':applied[outside].tolist(),'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'outputs':{p.name:sha(p) for p in out.glob('*.gz')}}
 (out/'report.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result),flush=True)
if __name__=='__main__':main()
