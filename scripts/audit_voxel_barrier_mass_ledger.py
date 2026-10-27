#!/usr/bin/env python3
"""Audit a frozen channel's streaming/collision ledger independently."""
import csv,hashlib,json,math,shutil,time
from pathlib import Path
import numpy as np
from audit_voxel_barrier_channel import DIRECTIONS,W
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT/'data/direct-flow-validation/voxel-barrier-mass-ledger-v1';OLD=ROOT/'data/direct-flow-validation/voxel-barrier-channel-v1/n16-d2-cpu';OUT=ROOT/'data/direct-flow-validation/voxel-barrier-mass-audit-v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
OUT.mkdir();start=time.monotonic();run=json.loads((BASE/'run.json').read_text());assert run['exit_code']==0 and run['bitwise_replay']
for f,h in run['inputs'].items():assert sha(OLD/f)==h
for f,h in run['outputs'].items():assert sha(BASE/'trace'/f)==h
for f,h in run['source_sha256'].items():assert sha(BASE/'sources'/f)==h
assert sha(BASE/'trace/final.f32')==sha(OLD/'final.f32')
with (BASE/'trace/ledger.csv').open() as f:rows=list(csv.DictReader(f))
assert len(rows)==6144 and [int(x['step']) for x in rows]==list(range(6144))
before=np.array([float(x['before']) for x in rows]);stream=np.array([float(x['streamed']) for x in rows]);after=np.array([float(x['after']) for x in rows]);assert np.all(np.isfinite([before,stream,after]))
stream_total=math.fsum((stream-before).tolist());collision_total=math.fsum((after-stream).tolist());endpoint=float(after[-1]-before[0]);residual=endpoint-stream_total-collision_total
assert abs(residual)<1e-9 and np.max(np.abs(before[1:]-after[:-1]))<1e-9
bits=np.fromfile(OLD/'barriers.u32',dtype='<u4').reshape(4,32,4)
opp=np.array([0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]);details=[]
max_mass=0.;max_pop=0.
for step in [0,1,1023,3071,6143]:
 path=BASE/'trace';old=np.fromfile(path/f'{step:04}-before.f32',dtype='<f4').reshape(4,32,4,19)
 saved_stream=np.fromfile(path/f'{step:04}-stream.f32',dtype='<f4').reshape(4,32,4,19)
 actual=np.fromfile(path/f'{step:04}-after.f32',dtype='<f4').reshape(4,32,4,19)
 independent=np.empty_like(old)
 for q,(cx,cy,cz) in enumerate(DIRECTIONS):
  pulled=np.roll(old[:,:,:,q],shift=(int(cz),int(cy),int(cx)),axis=(0,1,2))
  blocked=(bits & np.uint32(1<<opp[q]))!=0
  independent[:,:,:,q]=np.where(blocked,old[:,:,:,opp[q]],pulled)
 assert np.array_equal(independent,saved_stream)
 masses=[float(np.sum(x.astype(np.float64)+W)) for x in [old,independent,actual]]
 stored=[before[step],stream[step],after[step]]
 disagreement=max(abs(a-b) for a,b in zip(masses,stored));max_mass=max(max_mass,disagreement);assert disagreement<1e-9
 # A separate f64 implementation checks the collision step; arithmetic is
 # deliberately higher precision than the f32 production update.
 g=independent.astype(np.float64);delta=(sum(W)-1.)+g.sum(axis=3);rho=1+delta
 momentum=g@DIRECTIONS;acc=float(np.float32(.001*(1/512)**2/(1/16)))
 u=momentum/rho[:,:,:,None];u[:,:,:,0]+=.5*acc
 speed=np.sum(u*u,axis=3);cu=u@DIRECTIONS.T
 omega=float(np.float32(1/(.5+3*.1*(1/512)/(1/16)**2)))
 equilibrium=W*(delta[:,:,:,None]+rho[:,:,:,None]*(3*cu+4.5*cu**2-1.5*speed[:,:,:,None]))
 force=W*(1-.5*omega)*rho[:,:,:,None]*acc*(3*(DIRECTIONS[:,0]-u[:,:,:,0,None])+9*cu*DIRECTIONS[:,0])
 reference=g-omega*(g-equilibrium)+force
 difference=float(np.max(np.abs(reference-actual.astype(float))));max_pop=max(max_pop,difference);assert difference<1e-7
 details.append({'step':step,'mass_difference':disagreement,'f64_collision_max_population_difference':difference,'stream_change':masses[1]-masses[0],'collision_change':masses[2]-masses[1]})
result={'status':'passed','steps':6144,'bitwise_monolithic_replay':True,'initial_mass':float(before[0]),'final_mass':float(after[-1]),'total_change':endpoint,'stream_change':stream_total,'collision_change':collision_total,'ledger_residual':residual,'max_absolute_step_stream_change':float(np.max(np.abs(stream-before))),'sum_abs_step_stream_changes':math.fsum(np.abs(stream-before).tolist()),'sum_abs_step_collision_changes':math.fsum(np.abs(after-stream).tolist()),'max_snapshot_mass_disagreement':max_mass,'max_f64_collision_population_difference':max_pop,'samples':details,'audit_sha256':sha(Path(__file__)),'reference_sha256':sha(Path(__file__).with_name('audit_voxel_barrier_channel.py')),'run_sha256':sha(BASE/'run.json'),'wall_seconds':time.monotonic()-start,'scope':'Previously observed CPU channel; collision contribution is measured, but individual causes of floating-point residual are not isolated.'}
(OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n');shutil.copy2(Path(__file__),OUT/'audit_voxel_barrier_mass_ledger.py');print(json.dumps({k:result[k] for k in ('total_change','stream_change','collision_change','ledger_residual','max_snapshot_mass_disagreement','max_f64_collision_population_difference','wall_seconds')},indent=2))
