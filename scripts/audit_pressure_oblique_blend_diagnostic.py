#!/usr/bin/env python3
"""Independently recheck the saved full-3D first and terminal steps."""
import gzip,json,resource,sys,time
from pathlib import Path
import numpy as np
from audit_pressure_oblique_wall_velocity_f64 import ratios
from audit_pressure_corner_wall_velocity_f64 import component_step
from audit_sparse_pressure_replay import W,C
from audit_fractional_angle_holdout import geometric_reference,exact as reference_velocity,L,RHO,G,T
from run_pressure_oblique_blend_diagnostic import ROOT,D,sha

def read(p):
 with gzip.open(p,'rb') as f:return np.frombuffer(f.read(),'<f8').reshape(-1,19)
def main():
 out=Path(sys.argv[1]);start=time.monotonic();run=json.loads((out/'run.json').read_text());assert len(run['cases'])==15
 for f,h in run['source_sha256'].items():assert sha(out/'sources'/f)==sha(ROOT/f)==h
 old=json.loads((D/'fractional-angle-f64-v1/run.json').read_text());records={}
 for key,meta in run['cases'].items():
  assert meta['exit_code']==0 and sha(out/(key+'.stdout'))==meta['stdout_sha256'] and sha(out/(key+'.stderr'))==meta['stderr_sha256'];source=ROOT/meta['source']
  for f,h in meta['input_hashes'].items():assert sha(source/f)==h
  r=json.loads((source/'report.json').read_text());idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);frac=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');case=out/key;rec=json.loads((case/'report.json').read_text());alpha=rec['alpha'];assert alpha in (0,.25,.5,.75,1)
  for f,h in rec['outputs'].items():assert sha(case/f)==h
  exact,ids,dist=ratios(nodes,r,'wall_velocity');assert len(ids)==4;applied=1+alpha*(exact-1);first=read(case/'first.f64.gz');before=read(case/'before.f64.gz');end=read(case/'terminal.f64.gz');assert len(first)*4==len(initial);first_error=float(np.max(abs(component_step(initial,src,nodes,idx,frac,r,applied)-np.tile(first,(4,1)))));last_error=float(np.max(abs(component_step(np.tile(before,(4,1)),src,nodes,idx,frac,r,applied)-np.tile(end,(4,1)))));assert max(first_error,last_error)<=1e-12
  offset=float(np.float32(W.sum()-1));u=(end@C)/(1+offset+end.sum(axis=1))[:,None];mach=float(np.linalg.norm(u,axis=1).max()*np.sqrt(3));assert abs(mach-rec['terminal_mach'])<1e-12 and np.isfinite(before).all() and np.all(before+W>0)
  if rec['completed']:assert rec['steps_completed']==r['steps'] and rec['stopped_reason'] is None and np.all(end+W>0) and mach<=.15
  else:assert rec['stopped_reason'] in ('mach','nonpositive','nonfinite') and (mach>.15 or not np.all(end+W>0) or not np.isfinite(end).all())
  reference_discrepancy=None;wall_discrepancy=None
  if rec['completed']:
   full=np.tile(end,(4,1));rho=np.zeros(len(idx));moment=np.zeros((len(idx),3))
   for q in range(19):
    pop=full[:,q]+W[q];rho+=pop
    for axis in range(3):moment[:,axis]+=pop*C[q,axis]
   vel=moment/rho[:,None]*(r['spacing_m']/r['timestep_s']);density=rho*r['density_kg_m3'];eo,_,_,_,ss,rr=geometric_reference(r);sel=eo[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);ref=reference_velocity(rr[idx][sel],T);norm=np.linalg.norm(ref);rp=G*(L/2-ss[idx][sel]);vv=vel[sel];ax=vv[:,0]*r['cos']+vv[:,1]*r['sin'];tr=-vv[:,0]*r['sin']+vv[:,1]*r['cos'];pressure=(density[sel]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3
   vals={'velocity_error':float(np.linalg.norm(ax-ref)/norm),'pressure_error':float(np.linalg.norm(pressure-rp)/np.linalg.norm(rp)),'transverse_fraction':float(np.linalg.norm(np.column_stack((tr,vv[:,2])))/norm)};reference_discrepancy=max(abs(vals[k]-rec['reference_errors'][k]) for k in vals);assert reference_discrepancy<=1e-12
   inv={int(v):i for i,v in enumerate(idx)};res=[]
   for j,d in enumerate(dist):
    if d is None:continue
    gi=full[inv[int(nodes[j,0])]];ii=full[inv[int(nodes[j,1])]];ug=(gi@C)/(1+offset+gi.sum());ui=(ii@C)/(1+offset+ii.sum());weight=d[1]/(d[1]-d[0]);res.append(float(np.linalg.norm((1-weight)*ui+weight*ug)))
   wall_discrepancy=abs(max(res)-rec['wall_residual_lattice']);assert wall_discrepancy<=1e-12
  factor=int(key[0]);prior_error=None
  if alpha==0:
   assert rec['completed'];p=D/'fractional-angle-f64-v1'/f'{factor}x'/'final.f64';assert sha(p)==old['cases'][f'{factor}x']['outputs']['final.f64'];arch=np.fromfile(p,'<f8').reshape(-1,19);prior_error=float(np.max(abs(arch-np.tile(end,(4,1)))));assert prior_error<=1e-12
  if alpha==1 and factor in (2,4):
   assert rec['steps_completed']=={2:195,4:143}[factor] and rec['stopped_reason']=='mach';p=D/'pressure-oblique-local-growth-v1'/f'{factor}x'/'candidate-mach.f64.gz';arch=read(p);prior_error=float(np.max(abs(arch-np.tile(end,(4,1)))));assert prior_error<=1e-12
  records[key]={'first_step_max_error':first_error,'terminal_step_max_error':last_error,'archived_endpoint_max_error':prior_error,'reference_discrepancy':reference_discrepancy,'wall_discrepancy':wall_discrepancy,'verified':True}
 audit={'schema':'pressure-oblique-blend-diagnostic-audit-v1','status':'passed','audit_integrity':'passed','run_sha256':sha(out/'run.json'),'audit_script_sha256':sha(Path(__file__)),'results':records,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False};(out/'audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps({'status':'passed','cases':len(records),'max_step_error':max(max(v['first_step_max_error'],v['terminal_step_max_error']) for v in records.values())}))
if __name__=='__main__':main()
