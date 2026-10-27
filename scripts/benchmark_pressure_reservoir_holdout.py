#!/usr/bin/env python3
"""Reversed-flow asymmetric-reservoir synthetic holdout campaign."""
import argparse,json,math,shutil,time
from pathlib import Path
import validate_synthetic_shunt as common
REF=Path('data/direct-flow-validation/pressure-reservoir-holdout-reference-v1');CASES=((12,123),(24,492),(24,984),(24,1968))
def main(out):
 start=time.monotonic();out.mkdir(parents=True,exist_ok=False);reference=json.loads((REF/'results.json').read_text())
 if not reference['passed']:raise RuntimeError('unconverged frozen reference')
 for p,h in reference['source_sha256'].items():
  if common.sha(REF/'sources'/p)!=h or common.sha(Path(p))!=h:raise RuntimeError('reference source')
 paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-reservoir-holdout-plan.md','docs/pressure-reservoir-collision-budget-plan.md','scripts/benchmark_pressure_reservoir_holdout.py','scripts/validate_synthetic_shunt.py')]
 for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
 hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
 build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel','--example','pressure_reservoir_holdout','--locked','--offline'],out/'build.stdout',out/'build.stderr',start+1800)
 if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build failed')
 exe=out/'holdout';shutil.copy2('target/release/examples/pressure_reservoir_holdout',exe);refs={(r['n'],r['steps']):r for r in reference['cases']};rows=[];metrics={};issues=[]
 for n,steps in CASES:
  name=f'holdout-{n}-{steps}';target=out/name;row=common.execute([str(exe),str(n),str(steps),str(target)],out/(name+'.stdout'),out/(name+'.stderr'),start+1800);row['name']=name
  if row['exit_code'] or not row['resource_passed'] or not (target/'report.json').exists():row['passed']=False;rows.append(row);issues.append('run '+name);continue
  report=json.loads((target/'report.json').read_text());records=report['records'];ref=refs[n,steps];ps=ref['pressure_scale_pa'];qs=ref['flow_scale_m3_s'];rho=report['density_kg_m3'];mass0=records[0]['channel_initial_mass_kg']+rho*sum(report['initial_volume_m3']);samples=[];pe=[];qe=[]
  for p in ref['modes_64_steps_32000']:
   x=records[p['step']-1];pressure=x['pressure_pa'];dp=pressure[0]-pressure[1];qin=-x['inlet_outward_nominal_m3_s'];qout=x['outlet_outward_nominal_m3_s']
   pe.append(max(abs(dp-p['pressure_difference_pa']),abs(pressure[0]-p['left_pressure_pa']),abs(pressure[1]-p['right_pressure_pa']))/ps)
   qe.append(max(abs(qin-p['midpoint_flow_m3_s']),abs(qout-p['midpoint_flow_m3_s']))/qs)
   samples.append({'step':p['step'],'time_s':x['time_s'],'pressure_pa':pressure,'reference_pressure_pa':[p['left_pressure_pa'],p['right_pressure_pa']],
    'pressure_difference_pa':dp,'reference_pressure_difference_pa':p['pressure_difference_pa'],'inlet_flow_m3_s':qin,'outlet_flow_m3_s':qout,'reference_flow_m3_s':p['midpoint_flow_m3_s']})
  collision=math.fsum(x['collision_mass_change_kg'] for x in records);drift=records[-1]['channel_final_mass_kg']+rho*sum(records[-1]['volume_m3'])-mass0
  absolute_source=math.fsum(abs(x['collision_mass_change_kg']) for x in records)
  checks={'initial':report['initial_max_pressure_error_pa']<=1e-5 and report['initial_max_velocity_m_s']<=1e-12 and report['collision_mode']=='RestMassCorrection',
   'steps':len(records)==steps,'finite_positive':all(all(math.isfinite(v) and v>0 for v in x['volume_m3']) and x['channel_maximum_mach']<=.15 for x in records),
   'pressure_roundtrip':all(x['pressure_roundtrip_max_pa']<=1e-5 for x in records),'probe':all(x['probe_transfer_max_difference_kg']<=1e-13 for x in records),
   'channel_mass':all(abs(x['channel_mass_residual_kg'])/x['channel_initial_mass_kg']<=1e-8 for x in records),
   'global_mass':all(abs(x['global_mass_residual_kg'])/mass0<=1e-9 for x in records),'collision':abs(collision)/records[0]['channel_initial_mass_kg']<=1e-8,
   'source_budget':report['maximum_relative_collision_source']==1e-8 and report['collision_source_reference_mass_kg']==records[0]['channel_initial_mass_kg'] and abs(report['collision_source_accumulated_kg']-absolute_source)<=1e-23 and absolute_source/report['collision_source_reference_mass_kg']<=1e-8,
   'reverse_flow':samples[-1]['inlet_flow_m3_s']<0 and samples[-1]['outlet_flow_m3_s']<0 and samples[-1]['reference_flow_m3_s']<0}
  m={'maximum_pressure_error':max(pe),'maximum_flow_error':max(qe),'samples':samples,'cumulative_collision_kg':collision,'uncorrected_total_drift_kg':drift,
   'absolute_collision_source_kg':absolute_source,'relative_absolute_collision_source':absolute_source/report['collision_source_reference_mass_kg'],
   'max_pressure_roundtrip_pa':max(x['pressure_roundtrip_max_pa'] for x in records),'max_global_mass_relative':max(abs(x['global_mass_residual_kg'])/mass0 for x in records)}
  row.update({'passed':all(checks.values()),'checks':checks,'metrics':m,'report_sha256':common.sha(target/'report.json'),'initial_sha256':common.sha(target/'initial.f32'),'final_sha256':common.sha(target/'final.f32')});rows.append(row);metrics[n,steps]=m
  if not row['passed']:issues.append('checks '+name)
  print(json.dumps({'name':name,'passed':row['passed'],'pressure_error':m['maximum_pressure_error'],'flow_error':m['maximum_flow_error']}),flush=True)
 gates={};diff={}
 if len(metrics)==4:
  a=metrics[12,123];b=metrics[24,492];ps=refs[24,492]['pressure_scale_pa'];qs=refs[24,492]['flow_scale_m3_s']
  last=lambda steps:metrics[24,steps]['samples'][-1]
  diff={'pressure':[abs(last(x)['pressure_difference_pa']-last(y)['pressure_difference_pa'])/ps for x,y in ((492,984),(984,1968))],
   'flow':[abs(last(x)['outlet_flow_m3_s']-last(y)['outlet_flow_m3_s'])/qs for x,y in ((492,984),(984,1968))]}
  gates={'fine_accuracy':b['maximum_pressure_error']<=.1 and b['maximum_flow_error']<=.1,'pressure_refinement':b['maximum_pressure_error']<a['maximum_pressure_error'],
    'flow_refinement':b['maximum_flow_error']<a['maximum_flow_error'],'pressure_sensitivity':diff['pressure'][1]<=.02 and diff['pressure'][1]<=diff['pressure'][0],
    'flow_sensitivity':diff['flow'][1]<=.02 and diff['flow'][1]<=diff['flow'][0]}
 else:gates={'complete':False}
 checks={'complete':len(rows)==4 and all(x['passed'] for x in rows),'gates':all(gates.values()),'sources':all(common.sha(p)==h for p,h in hashes.items()),
  'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
 result={'schema':'pressure-reservoir-holdout-v1','passed':all(checks.values()),'checks':checks,'gates':gates,'time_differences':diff,'issues':issues,'rows':rows,
  'source_sha256':hashes,'binary_sha256':common.sha(exe),'reference_sha256':common.sha(REF/'results.json'),'build':build,'wall_s':time.monotonic()-start,
  'previous_legacy_failure_preserved':True,'original_beltrami_still_failed':True,'gpu_tested':False,'clinical_acceptance':False}
 (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'gates':gates,'time_differences':diff,'issues':issues}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
