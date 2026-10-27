#!/usr/bin/env python3
"""Saved-mode population localization and trajectory-difference comparison."""
from collections import deque
import gzip,hashlib,json,resource,shutil,time
from pathlib import Path
import numpy as np
from audit_pressure_oblique_wall_velocity_f64 import ratios
from audit_sparse_pressure_replay import W

ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/direct-flow-validation';MODES=DATA/'pressure-oblique-linearized-mode-v1';MODE_AUDIT=DATA/'pressure-oblique-linearized-mode-audit-v1/audit.json';GROWTH=DATA/'pressure-oblique-local-growth-v1';GROWTH_AUDIT=DATA/'pressure-oblique-local-growth-audit-v3/audit.json';TIMED=DATA/'fractional-angle-timestep-v1';OUT=DATA/'pressure-oblique-mode-localization-v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def gz(p,columns):
 with gzip.open(p,'rb') as f:return np.frombuffer(f.read(),'<f8').reshape(-1,columns)
def main():
 OUT.mkdir();start=time.monotonic();files=['docs/pressure-oblique-mode-localization-plan.md','scripts/analyze_pressure_oblique_mode_localization.py','scripts/audit_pressure_oblique_mode_localization.py','scripts/audit_pressure_oblique_wall_velocity_f64.py','scripts/run_pressure_oblique_wall_velocity_f64.py','scripts/audit_pressure_corner_wall_velocity_f64.py','scripts/run_pressure_corner_wall_velocity_f64.py','scripts/audit_pressure_cap_wall_phase.py','scripts/run_pressure_cap_wall_phase.py','scripts/audit_fractional_angle_holdout.py','scripts/run_fractional_angle_holdout.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py'];sources={}
 for f in files:
  dst=OUT/'sources'/f;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/f,dst);sources[f]=sha(dst)
 mr=json.loads((MODES/'run.json').read_text());ma=json.loads(MODE_AUDIT.read_text());gr=json.loads((GROWTH/'run.json').read_text());ga=json.loads(GROWTH_AUDIT.read_text());tr=json.loads((TIMED/'run.json').read_text());assert ma['status']=='passed' and ma['audit_integrity']=='passed' and ma['run_sha256']==sha(MODES/'run.json') and ga['status']=='passed' and ga['audit_integrity']=='passed' and ga['run_sha256']==sha(GROWTH/'run.json')
 for base,record in ((MODES,mr),(GROWTH,gr)):
  for f,h in record['source_sha256'].items():assert sha(base/'sources'/f)==h
 results={};vectors={};bases={}
 for factor in (2,4):
  name=f'{factor}x-wall_velocity';m=MODES/name;grow=GROWTH/f'{factor}x';source=TIMED/f'fractional-16-{factor}x-cpu';assert ma['results'][name]['verified_amplifying_mode'] and ga['results'][f'{factor}x']['verified']
  for base,key,record in ((m,name,mr),(grow,f'{factor}x',gr),(source,source.name,tr)):
   for f,h in record['cases' if record is not tr else 'runs'][key]['outputs'].items():assert sha(base/f)==h
  report=json.loads((source/'report.json').read_text());idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);nx,ny,nz=report['dimensions'];plane=nx*ny;base=idx[idx<plane];lookup={int(d):i for i,d in enumerate(base)};assert len(base)*nz==len(idx)
  vector_data=gz(m/'eigenvector.f64.gz',2);vector=vector_data[:,0]+1j*vector_data[:,1];assert len(vector)==len(base)*19 and abs(float(np.linalg.norm(vector))-1)<1e-10
  applied,scaled,_=ratios(nodes,report,'wall_velocity');scaled0={int(d%plane) for d in scaled};ghosts={int(d%plane) for d in nodes[:,0]};assert len(scaled0)==1 and scaled0<=ghosts
  energy=np.sum(abs(vector.reshape(-1,19))**2,axis=1);scaled_mask=np.array([int(d) in scaled0 for d in base]);ghost_mask=np.array([int(d) in ghosts for d in base]);assert abs(float(energy.sum())-1)<1e-10
  neighbors=[set() for _ in base]
  for k,raw in enumerate(src[idx<plane]):
   for value in raw:
    j=lookup[int(idx[int(value)//19]%plane)];neighbors[k].add(j);neighbors[j].add(k)
  distance=[-1]*len(base);queue=deque()
  for d in scaled0:distance[lookup[d]]=0;queue.append(lookup[d])
  while queue:
   i=queue.popleft()
   for j in neighbors[i]:
    if distance[j]<0:distance[j]=distance[i]+1;queue.append(j)
  d=np.asarray(distance);within={str(k):float(energy[(d>=0)&(d<=k)].sum()) for k in (0,1,2,4,8)};top=[]
  for i in np.argsort(-energy)[:10]:
   dense=int(base[i]);top.append({'dense':dense,'xy':[dense%nx,dense//nx%ny],'population_norm_fraction':float(energy[i]),'graph_distance':int(d[i]),'kind':'scaled_ghost' if scaled_mask[i] else 'other_ghost' if ghost_mask[i] else 'interior'})
  comparisons={}
  for point in ('before-mach','mach'):
   a=gz(grow/('baseline-'+point+'.f64.gz'),19);b=gz(grow/('candidate-'+point+'.f64.gz'),19);assert len(a)==len(b)==len(idx) and np.isfinite(a).all() and np.isfinite(b).all() and np.all(a+W>0) and np.all(b+W>0)
   delta=(b[idx<plane]-a[idx<plane]).reshape(-1);norm=float(np.linalg.norm(delta));assert norm>0;comparisons[point]={'population_difference_norm':norm,'absolute_right_mode_cosine':float(abs(np.vdot(vector,delta))/norm)}
  results[name]={'scaled_ghost_norm_fraction':float(energy[scaled_mask].sum()),'other_ghost_norm_fraction':float(energy[ghost_mask&~scaled_mask].sum()),'interior_norm_fraction':float(energy[~ghost_mask].sum()),'within_graph_hops':within,'unreachable_norm_fraction':float(energy[d<0].sum()),'top_cells':top,'trajectory_difference':comparisons};vectors[factor]=vector;bases[factor]=base
 assert np.array_equal(bases[2],bases[4]);overlap=float(abs(np.vdot(vectors[2],vectors[4])))
 out={'schema':'pressure-oblique-mode-localization-v1','mode_run_sha256':sha(MODES/'run.json'),'mode_audit_sha256':sha(MODE_AUDIT),'growth_run_sha256':sha(GROWTH/'run.json'),'growth_audit_sha256':sha(GROWTH_AUDIT),'timed_run_sha256':sha(TIMED/'run.json'),'source_sha256':sources,'results':results,'mode_overlap_magnitude':overlap,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'integrity_passed':True,'clinical_validation':False}
 (OUT/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'integrity_passed':True,'mode_overlap_magnitude':overlap,'results':results}))
if __name__=='__main__':main()
