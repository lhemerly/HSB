#!/usr/bin/env python3
"""Matched normalized-weight versus archived rounded-weight f64 diagnostic."""
import argparse,json,math,shutil,time
from pathlib import Path
import validate_synthetic_shunt as common
ROOT=Path('data/direct-flow-validation');SEEDS=ROOT/'pressure-reservoir-initialization-followup-v1';PREV=ROOT/'pressure-reservoir-precision-v1';REF=ROOT/'pressure-reservoir-reference-v1/results.json'
def main(out):
 start=time.monotonic();out.mkdir(parents=True,exist_ok=False);previous=json.loads((PREV/'results.json').read_text());seeds=json.loads((SEEDS/'results.json').read_text());ref=json.loads(REF.read_text())
 if not previous['passed'] or seeds['passed'] or common.sha(REF)!=previous['reference_sha256']:raise RuntimeError('prior evidence')
 refcases={(x['n'],x['steps']):x for x in ref['cases']};oldrows={x['name']:x for x in previous['rows']};seedrows={x['name']:x for x in seeds['rows']}
 paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-reservoir-weight-normalization-plan.md','scripts/diagnose_pressure_reservoir_weights.py','scripts/validate_synthetic_shunt.py')]
 paths.extend(x for name in ('hemo-core','hemo-solver-3d') for x in (Path('crates')/name).rglob('*') if x.is_file())
 hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
 build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--example','pressure_reservoir_normalized_weights','--locked','--offline'],out/'build.stdout',out/'build.stderr',start+1800)
 if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build')
 exe=out/'normalized-weight';shutil.copy2('target/release/examples/pressure_reservoir_normalized_weights',exe)
 rows=[];data={};issues=[]
 for steps in (363,726,1452):
  name=f'coupled-16-{steps}';initial=SEEDS/name/'initial.f32';prior=PREV/name/'report.json'
  if common.sha(initial)!=seedrows[name]['initial_sha256'] or common.sha(prior)!=oldrows[name]['report_sha256']:raise RuntimeError('prior hash')
  row=common.execute([str(exe),str(initial),str(steps),str(out/name)],out/(name+'.stdout'),out/(name+'.stderr'),start+1800);row['name']=name
  if row['exit_code'] or not row['resource_passed']:row['passed']=False;rows.append(row);issues.append('run '+name);continue
  report=json.loads((out/name/'report.json').read_text());old=json.loads(prior.read_text());rr=report['records'];oo=old['records'];case=refcases[16,steps];ps=case['initial_pressure_difference_pa'];qs=case['reference_flow_scale_m3_s'];dt=.2/steps
  dp=lambda r:r['pressure_pa'][0]-r['pressure_pa'][1]
  idx=range(steps//363-1,steps,steps//363)
  pmax=max(abs(dp(rr[k])-dp(oo[k]))/ps for k in idx)
  qmax=max(abs(rr[k][side+'_outward_mass_kg']-oo[k][side+'_outward_mass_kg'])/(1060*dt*qs) for k in idx for side in ('inlet','outlet'))
  phases=[]
  for ph in case['modes_64_steps_32000']:
   k=ph['step']-1;phases.append({'step':ph['step'],'pressure_difference_pa':dp(rr[k]),'old_pressure_difference_pa':dp(oo[k]),
     'inlet_flow_m3_s':-rr[k]['inlet_outward_mass_kg']/1060/dt,'outlet_flow_m3_s':rr[k]['outlet_outward_mass_kg']/1060/dt})
  current_collision=math.fsum(x['collision_mass_change_kg'] for x in rr);old_collision=math.fsum(x['collision_mass_change_kg'] for x in oo)
  m={'initial_physical_population_change':report['initial_max_physical_population_change'],'weight_sum':report['normalized_weight_sum'],
   'max_pressure_difference_normalized':pmax,'max_flow_difference_normalized':qmax,'cumulative_collision_kg':current_collision,
   'old_cumulative_collision_kg':old_collision,'relative_cumulative_collision':abs(current_collision)/report['initial_total_mass_kg'],
   'max_global_relative_residual':max(abs(x['global_mass_residual_kg'])/report['initial_total_mass_kg'] for x in rr),
   'maximum_mach':max(x['maximum_mach'] for x in rr),'samples':phases}
  checks={'steps':len(rr)==steps,'initial_population':m['initial_physical_population_change']<=1e-15,
   'cumulative_collision':m['relative_cumulative_collision']<=1e-10,'mass':m['max_global_relative_residual']<=1e-9,
   'mach':m['maximum_mach']<=.15,'positive_volume':all(all(math.isfinite(v) and v>0 for v in x['volume_m3']) for x in rr)}
  row.update({'passed':all(checks.values()),'checks':checks,'metrics':m,'initial_sha256':common.sha(initial),'old_report_sha256':common.sha(prior),
    'report_sha256':common.sha(out/name/'report.json'),'final_sha256':common.sha(out/name/'final.f64')});rows.append(row);data[steps]=m
  if not row['passed']:issues.append('checks '+name)
  print(json.dumps({'name':name,'passed':row['passed'],'collision_kg':current_collision,'old_collision_kg':old_collision,'pressure_difference':pmax}),flush=True)
 sensitivity={}
 if len(data)==3:
  ps=refcases[16,363]['initial_pressure_difference_pa'];get=lambda n,k:data[n]['samples'][-1][k]
  p=[(get(b,'pressure_difference_pa')-get(a,'pressure_difference_pa'))/ps for a,b in ((363,726),(726,1452))]
  oldp=[(get(b,'old_pressure_difference_pa')-get(a,'old_pressure_difference_pa'))/ps for a,b in ((363,726),(726,1452))]
  sensitivity={'signed_pressure_changes':p,'old_signed_pressure_changes':oldp,'pressure_trend':abs(p[1])<=.02 and abs(p[1])<=abs(p[0])}
 checks={'complete':len(rows)==3 and all(x['passed'] for x in rows),'sources':all(common.sha(p)==h for p,h in hashes.items()),
   'resources':time.monotonic()-start<=1800 and sum(x.stat().st_size for x in out.rglob('*') if x.is_file())<=1024**3}
 result={'schema':'pressure-reservoir-normalized-weight-diagnostic-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'rows':rows,
  'sensitivity':sensitivity,'reference_sha256':common.sha(REF),'prior_sha256':common.sha(PREV/'results.json'),'seed_campaign_sha256':common.sha(SEEDS/'results.json'),
  'source_sha256':hashes,'binary_sha256':common.sha(exe),'build':build,'wall_s':time.monotonic()-start,'original_campaign_failed':True,'clinical_acceptance':False}
 (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'sensitivity':sensitivity}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
