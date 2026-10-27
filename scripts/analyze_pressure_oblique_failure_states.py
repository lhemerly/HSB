#!/usr/bin/env python3
"""Decompose saved invalid-state populations without running the solver."""
import gzip,hashlib,json,math,resource,shutil,time
from pathlib import Path
import numpy as np
from audit_pressure_oblique_wall_velocity_f64 import ratios
from audit_sparse_pressure_vulkan import C,W

ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/direct-flow-validation';BASE=DATA/'fractional-angle-timestep-v1';PROBE=DATA/'pressure-oblique-ghost-failure-probe-v1';AUDIT=DATA/'pressure-oblique-ghost-failure-probe-audit-v3/audit.json';OUT=DATA/'pressure-oblique-failure-states-v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def read_gz(path):
 with gzip.open(path,'rb') as f:return np.frombuffer(f.read(),'<f8').reshape(-1,19)
def state_summary(g,idx,nodes,scaled):
 population=g+W;bad_nonfinite=~np.isfinite(g);bad_nonpositive=np.isfinite(population)&(population<=0);ghosts={int(x) for x in nodes[:,0]};scaled=set(scaled);group=np.array(['scaled_ghost' if int(d) in scaled else 'other_ghost' if int(d) in ghosts else 'interior' for d in idx]);groups={}
 for name in ('interior','other_ghost','scaled_ghost'):
  choose=group==name;bad=bad_nonfinite[choose]|bad_nonpositive[choose];where=np.argwhere(bad);selected=idx[choose];groups[name]={'nonfinite_populations':int(bad_nonfinite[choose].sum()),'nonpositive_populations':int(bad_nonpositive[choose].sum()),'affected_dense_cells':sorted({int(selected[row]) for row,_ in where}),'affected_directions':sorted({int(q) for _,q in where})}
 offset=float(np.float32(W.sum()-1));density=1+offset+g.sum(axis=1);valid=np.isfinite(density)&(density>0)&np.isfinite(g).all(axis=1);mach=np.full(len(idx),np.nan)
 if valid.any():mach[valid]=np.sqrt(3)*np.linalg.norm((g[valid]@C)/density[valid,None],axis=1)
 high=np.isfinite(mach)&(mach>.15);imax=int(np.nanargmax(mach)) if np.isfinite(mach).any() else None
 return {'groups':groups,'positive_finite_density_cells':int(valid.sum()),'cells_over_mach_0_15':int(high.sum()),'maximum_mach_on_positive_finite_density':float(mach[imax]) if imax is not None else None,'maximum_mach_dense_cell':int(idx[imax]) if imax is not None else None}
def decomposition(before,after,idx,src,nodes,fractions,r,applied,reported_dense,q):
 inv={int(v):i for i,v in enumerate(idx)};node_position=np.flatnonzero(nodes[:,0]==reported_dense);assert len(node_position)==1;ni=int(node_position[0]);ghost=inv[int(nodes[ni,0])];adjacent=inv[int(nodes[ni,1])];stream=before.reshape(-1)[src[adjacent]].astype('f8');offset=float(np.float32(W.sum()-1));d=offset+float(stream.sum());u=(stream@C)/(1+d);tau=.5+3*(r['viscosity_pa_s']/r['density_kg_m3'])*r['timestep_s']/r['spacing_m']**2;omega=float(np.float32(1/tau))
 def equilibrium(delta,vel):
  cu=C@vel;speed=vel@vel;return W*(delta+(1+delta)*(3*cu+4.5*cu*cu-1.5*speed))
 collided=stream-omega*(stream-equilibrium(d,u));di=offset+float(collided.sum());ui=(collided@C)/(1+di);scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3;target=float(np.float32(r['pressure_pa'][int(nodes[ni,2])-1]/scale));frac=float(fractions[ni]);dg=target if frac==1 else di+(target-di)/frac;ug=ui*applied[ni];eqg=equilibrium(dg,ug);eqi=equilibrium(di,ui);eqpart=float(W[q]+eqg[q]);neq=float(collided[q]-eqi[q]);observed=float(W[q]+after[ghost,q]);reconstructed=eqpart+neq;fraction=abs(reconstructed-observed)/(1e-12+1e-9*max(abs(reconstructed),abs(observed)));assert fraction<=1.
 return {'ghost_dense':int(nodes[ni,0]),'adjacent_interior_dense':int(nodes[ni,1]),'port_id':int(nodes[ni,2]),'direction':q,'ghost_velocity_multiplier':float(applied[ni]),'ghost_density_delta':dg,'interior_density_delta':di,'target_density_delta':target,'cap_fraction':frac,'physical_population':observed,'equilibrium_population_component':eqpart,'copied_nonequilibrium_component':neq,'reconstructed_population':reconstructed,'tolerance_fraction':fraction}
def main():
 OUT.mkdir();start=time.monotonic();files=['docs/pressure-oblique-failure-state-plan.md','scripts/analyze_pressure_oblique_failure_states.py','scripts/audit_pressure_oblique_wall_velocity_f64.py','scripts/run_pressure_oblique_wall_velocity_f64.py','scripts/audit_pressure_corner_wall_velocity_f64.py','scripts/run_pressure_corner_wall_velocity_f64.py','scripts/audit_pressure_cap_wall_phase.py','scripts/run_pressure_cap_wall_phase.py','scripts/audit_fractional_angle_holdout.py','scripts/run_fractional_angle_holdout.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py'];sources={}
 for f in files:
  dst=OUT/'sources'/f;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/f,dst);sources[f]=sha(dst)
 run=json.loads((PROBE/'run.json').read_text());audit=json.loads(AUDIT.read_text());base=json.loads((BASE/'run.json').read_text());assert audit['status']=='passed' and audit['audit_integrity']=='passed' and audit['run_sha256']==sha(PROBE/'run.json') and run['timed_run_sha256']==sha(BASE/'run.json')
 for f,h in run['source_sha256'].items():assert sha(PROBE/'sources'/f)==h
 rows={}
 for factor in (2,4):
  name=f'{factor}x';p=PROBE/name;source=BASE/f'fractional-16-{factor}x-cpu';row=run['cases'][name]
  for f,h in row['outputs'].items():assert sha(p/f)==h
  for f,h in base['runs'][source.name]['outputs'].items():assert sha(source/f)==h
  rec=json.loads((p/'report.json').read_text());r=json.loads((source/'report.json').read_text());assert rec['status']=='sampled_invalid' and rec['sampled_step']==audit['results'][name]['sampled_step']
  idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');before=read_gz(p/'before.f64.gz');failed=read_gz(p/'failed.f64.gz');applied,scaled,_=ratios(nodes,r,'wall_velocity');assert len(before)==len(failed)==len(idx)
  pre=state_summary(before,idx,nodes,scaled);post=state_summary(failed,idx,nodes,scaled);assert sum(v['nonpositive_populations'] for v in post['groups'].values())==rec['nonpositive_count'] and sum(v['nonfinite_populations'] for v in post['groups'].values())==rec['nonfinite_count']
  components=decomposition(before,failed,idx,src,nodes,fractions,r,applied,rec['first_reported_dense_cell'],rec['first_reported_direction']);rows[name]={'sampled_step':rec['sampled_step'],'before':pre,'sampled_invalid':post,'first_reported_decomposition':components}
 result={'schema':'pressure-oblique-failure-states-v1','input_probe_run_sha256':sha(PROBE/'run.json'),'input_probe_audit_sha256':sha(AUDIT),'source_sha256':sources,'results':rows,'integrity_passed':True,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (OUT/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'integrity_passed':True,'wall_s':result['wall_s'],'results':rows}))
if __name__=='__main__':main()
