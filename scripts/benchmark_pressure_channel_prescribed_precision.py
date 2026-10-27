#!/usr/bin/env python3
"""Matched prescribed-pressure channel precision diagnostic."""
import argparse,json,math,shutil,time
from pathlib import Path
import numpy as np
import validate_synthetic_shunt as common
ROOT=Path('data/direct-flow-validation');OLD=ROOT/'pressure-channel-circulation-exchange-v1';REF=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json';AUDIT=Path('docs/evidence/pressure-channel-circulation-exchange-audit.json');RA=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json');STEPS=(492,984,1968)
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8');D=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
def fields(path,dtype,h,dt):
 g=np.fromfile(path,dtype=dtype).astype('f8').reshape(24,24,24,19);f=g+W;rho=f.sum(-1);p=(rho-1)*1060*(h/dt)**2/3;u=(f@D)/rho[...,None]*(h/dt);return p[:,:,1:-1],u[:,:,1:-1,:],bool(np.all(np.isfinite(f)) and np.all(f>0))
def main(out):
 start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False);old=json.loads((OLD/'results.json').read_text());audit=json.loads(AUDIT.read_text());ref=json.loads(REF.read_text());ra=json.loads(RA.read_text())
 if not (old['passed'] and audit['passed'] and audit['scientific_passed'] and audit['campaign_sha256']==common.sha(OLD/'results.json') and audit['audit_sha256']==common.sha('scripts/audit_pressure_channel_circulation_exchange.py') and ref['passed'] and ra['passed'] and common.sha(REF)==ra['reference_sha256']==old['reference_sha256']):raise RuntimeError('prior evidence')
 paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-channel-exchange-prescribed-precision-plan.md','scripts/benchmark_pressure_channel_prescribed_precision.py','scripts/audit_pressure_channel_prescribed_precision.py','scripts/validate_synthetic_shunt.py','scripts/audit_pressure_channel_circulation_exchange.py','scripts/audit_pressure_channel_circulation_wavefront.py')]
 for n in ('hemo-core','hemo-solver-3d'):paths.extend(p for p in (Path('crates')/n).rglob('*') if p.is_file())
 hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  q=out/'sources'/p;q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,q)
 build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--example','pressure_channel_prescribed_precision','--locked','--offline'],out/'build.stdout',out/'build.stderr',deadline)
 if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build')
 exe=out/'fixture';shutil.copy2('target/release/examples/pressure_channel_prescribed_precision',exe);rows=[];issues=[];priorrows={x['name']:x for x in old['rows']}
 for steps in STEPS:
  name='t'+str(steps);src=OLD/(name+'-cpu');prior=priorrows[name+'-cpu'];seed=src/'initial.f32';history=src/'report.json';base=json.loads(history.read_text());rc=next(x for x in ref['cases'] if x['n']==24 and x['steps']==steps);ps=rc['pressure_scale_pa'];qs=rc['flow_scale_m3_s']
  if any(common.sha(src/f)!=h for f,h in prior['files'].items()):raise RuntimeError('prior inputs '+name)
  folder=out/name;cmd=['bash','-c','ulimit -v 2097152; exec "$@"','bounded',str(exe),str(seed),str(history),str(steps),str(folder)];row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),deadline);row['name']=name;row['steps']=steps;rows.append(row)
  if row['exit_code'] or not row['resource_passed'] or not (folder/'report.json').exists():row['passed']=False;issues.append('run '+name);print(json.dumps({'name':name,'status':'failed','exit':row['exit_code']}),flush=True);continue
  rep=json.loads((folder/'report.json').read_text());single=rep['f32_records'];double=rep['f64_records'];h=rep['h'];dt=rep['dt'];scale=1060*dt*qs;mass0=rep['initial_channel_mass_kg'];oldrecs=base['records'];mapping={'inlet_outward_mass_kg':'inlet_outward_mass_kg','outlet_outward_mass_kg':'outlet_outward_mass_kg','collision_mass_change_kg':'collision_mass_change_kg','channel_initial_mass_kg':'channel_initial_mass_kg','channel_final_mass_kg':'channel_final_mass_kg','channel_mass_residual_kg':'channel_mass_residual_kg','maximum_mach':'channel_maximum_mach'}
  exact=len(single)==steps and all(x[a]==y[b] for x,y in zip(single,oldrecs) for a,b in mapping.items()) and common.sha(folder/'final.f32')==prior['files']['final.f32']
  discrepancy=max(abs(d[k]-s[k])/scale for d,s in zip(double,single) for k in ('inlet_outward_mass_kg','outlet_outward_mass_kg'));samples=[]
  for r in rc['samples']:
   s=single[r['step']-1];d=double[r['step']-1];q32=[-s['inlet_outward_mass_kg']/1060/dt,s['outlet_outward_mass_kg']/1060/dt];q64=[-d['inlet_outward_mass_kg']/1060/dt,d['outlet_outward_mass_kg']/1060/dt];samples.append({'step':r['step'],'time_s':r['time_s'],'midpoint_s':r['midpoint_s'],'reference_flow_m3_s':r['channel_flow_m3_s'],'f32_flow_m3_s':q32,'f64_flow_m3_s':q64,'f32_error_m3_s':[v-r['channel_flow_m3_s'] for v in q32],'f64_error_m3_s':[v-r['channel_flow_m3_s'] for v in q64]})
  phase=max(abs(v-w)/qs for x in samples for v,w in zip(x['f32_flow_m3_s'],x['f64_flow_m3_s']));p,u,ok32=fields(folder/'final.f32','<f4',h,dt);q,v,ok64=fields(folder/'final.f64','<f8',h,dt);pressure=float(np.max(abs(p-q))/ps);velocity=float(np.linalg.norm(u-v)/np.linalg.norm(u));sources={tag:{'net_kg':math.fsum(x['collision_mass_change_kg'] for x in rec),'absolute_kg':math.fsum(abs(x['collision_mass_change_kg']) for x in rec)} for tag,rec in [('f32',single),('f64',double)]}
  checks={'f32_replay':exact,'f64_steps':len(double)==steps and all(x['maximum_mach']<=.15 and abs(x['channel_mass_residual_kg'])/mass0<=1e-8 for x in double),'positive_final':ok32 and ok64,'precision_phase':phase<=.005,'precision_pressure':pressure<=.005,'precision_velocity':velocity<=.005}
  row.update({'passed':all(checks.values()),'checks':checks,'max_all_step_flow_difference':discrepancy,'max_phase_flow_difference':phase,'final_pressure_difference':pressure,'final_velocity_relative_l2':velocity,'source':sources,'samples':samples,'files':{p.name:common.sha(p) for p in folder.iterdir() if p.is_file()},'prior_input_sha256':prior['files']})
  if not row['passed']:issues.append('checks '+name)
  print(json.dumps({'name':name,'passed':row['passed'],'checks':checks,'flow_all':discrepancy,'pressure':pressure,'velocity':velocity,'wall_s':row['wall_s']}),flush=True)
 checks={'complete':len(rows)==3 and all(x['passed'] for x in rows),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3,'earlier_failure':not json.loads((ROOT/'pressure-channel-vessel-refinement-v1/results.json').read_text())['passed'],'beltrami_failure':not json.loads(Path('docs/evidence/direct-flow-after-continuity-beltrami-replay.json').read_text())['before_benchmark_passed']}
 result={'schema':'pressure-channel-prescribed-precision-campaign-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'rows':rows,'source_sha256':hashes,'binary_sha256':common.sha(exe),'prior_sha256':common.sha(OLD/'results.json'),'prior_audit_sha256':common.sha(AUDIT),'reference_sha256':common.sha(REF),'reference_audit_sha256':common.sha(RA),'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
 (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'issues':issues}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
