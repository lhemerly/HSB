#!/usr/bin/env python3
"""Convergence and matched-case diagnostics for a linear compressible model."""
import argparse,json,math,shutil,time
from pathlib import Path
import validate_synthetic_shunt as common
ROOT=Path('data/direct-flow-validation');PREV=ROOT/'pressure-reservoir-precision-v1';REF=ROOT/'pressure-reservoir-reference-v1/results.json';STEPS=(363,726,1452)
CONFIGS={'medium':(128,64,128000),'axial':(256,64,128000),'modal':(128,128,128000),'time':(128,64,256000)}
def main(out):
 start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
 prev=json.loads((PREV/'results.json').read_text());reference=json.loads(REF.read_text());refs={(x['n'],x['steps']):x for x in reference['cases']};pdict={x['name']:x for x in prev['rows']}
 if not prev['passed'] or common.sha(REF)!=prev['reference_sha256']:raise RuntimeError('prior/reference')
 paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-reservoir-compressibility-plan.md','docs/pressure-reservoir-compressibility-refinement-plan.md',
   'scripts/diagnose_pressure_reservoir_compressibility_refinement.py','scripts/validate_synthetic_shunt.py')]
 paths.extend(x for name in ('hemo-core','hemo-solver-3d') for x in (Path('crates')/name).rglob('*') if x.is_file())
 hashes={str(x):common.sha(x) for x in paths}
 for p in paths:
  dest=out/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
 build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--example','compressible_reservoir_reference','--locked','--offline'],out/'build.stdout',out/'build.stderr',start+1800)
 if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build')
 exe=out/'compressible-reservoir';shutil.copy2('target/release/examples/compressible_reservoir_reference',exe)
 rows=[];data={};issues=[];comparisons={}
 for steps in STEPS:
  name=f'coupled-16-{steps}';prior=pdict[name];src=PREV/name/'report.json'
  if not prior['passed'] or common.sha(src)!=prior['report_sha256']:raise RuntimeError('prior report')
  f64=json.loads(src.read_text());case=refs[16,steps];ps=case['initial_pressure_difference_pa'];qs=case['reference_flow_scale_m3_s']
  for variant,(j,m,n) in CONFIGS.items():
   key=f'{steps}-{variant}';row=common.execute([str(exe),str(steps),str(j),str(m),str(n),str(out/key)],out/(key+'.stdout'),out/(key+'.stderr'),start+1800);row['name']=key
   if row['exit_code'] or not row['resource_passed']:
    row['passed']=False;issues.append('run '+key);rows.append(row);continue
   report=json.loads((out/key/'report.json').read_text());observations=report['observations']; phases=case['modes_64_steps_32000']
   def obs(t):
    xs=[x for x in observations if abs(x['time_s']-t)<1e-13]
    if len(xs)!=1:raise RuntimeError('sample time')
    return xs[0]
   samples=[]
   for ph in phases:
    p=obs(ph['time_s']);q=obs(ph['midpoint_s']);lb=f64['records'][ph['step']-1];dt=.2/steps
    samples.append({'step':ph['step'],'pressure_difference_pa':p['pressure_difference_pa'],'inlet_flow_m3_s':q['inlet_flow_m3_s'],
      'outlet_flow_m3_s':q['outlet_flow_m3_s'],'lattice_pressure_difference_pa':lb['pressure_pa'][0]-lb['pressure_pa'][1],
      'lattice_inlet_flow_m3_s':-lb['inlet_outward_mass_kg']/1060/dt,'lattice_outlet_flow_m3_s':lb['outlet_outward_mass_kg']/1060/dt,
      'incompressible_pressure_difference_pa':ph['pressure_difference_pa'],'incompressible_midpoint_flow_m3_s':ph['midpoint_flow_m3_s']})
   checks={'samples':len(samples)==4,'finite':all(math.isfinite(v) for s in samples for v in s.values()),
      'volume':report['maximum_relative_volume_drift']<=1e-9,'energy':report['maximum_energy_fraction']<=1+1e-9 and report['maximum_energy_increment_fraction']<=1e-9}
   row.update({'passed':all(checks.values()),'checks':checks,'report_sha256':common.sha(out/key/'report.json'),
      'maximum_relative_volume_drift':report['maximum_relative_volume_drift'],'maximum_energy_increment_fraction':report['maximum_energy_increment_fraction'],
      'bulk_modulus_pa':report['bulk_modulus_pa']});rows.append(row);data[steps,variant]=samples
   if not row['passed']:issues.append('checks '+key)
   print(json.dumps({'name':key,'passed':row['passed'],'wall_s':row['wall_s']}),flush=True)
  if all((steps,v) in data for v in CONFIGS):
   a=data[steps,'medium'];diff={}
   for variant in ('axial','modal','time'):
    b=data[steps,variant];diff[variant]={'pressure':max(abs(x['pressure_difference_pa']-y['pressure_difference_pa'])/ps for x,y in zip(a,b)),
      'flow':max(abs(x[k]-y[k])/qs for x,y in zip(a,b) for k in ('inlet_flow_m3_s','outlet_flow_m3_s'))}
   medium=a;comparisons[str(steps)]={'convergence':diff,'converged':all(diff[v]['pressure']<=1e-6 and diff[v]['flow']<=1e-5 for v in ('axial','modal','time')),
    'samples':medium,'lattice_pressure_error':max(abs(x['pressure_difference_pa']-x['lattice_pressure_difference_pa'])/ps for x in medium),
    'lattice_flow_error':max(abs(x[k]-x['lattice_'+k])/qs for x in medium for k in ('inlet_flow_m3_s','outlet_flow_m3_s')),
    'compressible_incompressible_pressure_difference':max(abs(x['pressure_difference_pa']-x['incompressible_pressure_difference_pa'])/ps for x in medium),
    'compressible_incompressible_flow_difference':max(abs(x[k]-x['incompressible_midpoint_flow_m3_s'])/qs for x in medium for k in ('inlet_flow_m3_s','outlet_flow_m3_s'))}
 gates={'complete':len(rows)==12 and all(x['passed'] for x in rows),'converged':len(comparisons)==3 and all(x['converged'] for x in comparisons.values()),
    'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(x.stat().st_size for x in out.rglob('*') if x.is_file())<=1024**3}
 sensitivity={}
 if len(comparisons)==3:
  ps=refs[16,363]['initial_pressure_difference_pa'];final=lambda n:comparisons[str(n)]['samples'][-1]
  sensitivity={'model_pressure_differences':[abs(final(a)['pressure_difference_pa']-final(b)['pressure_difference_pa'])/ps for a,b in ((363,726),(726,1452))],
    'lattice_pressure_differences':[abs(final(a)['lattice_pressure_difference_pa']-final(b)['lattice_pressure_difference_pa'])/ps for a,b in ((363,726),(726,1452))]}
 first=ROOT/'pressure-reservoir-compressibility-v1/results.json';oldstudy=json.loads(first.read_text())
 if oldstudy['passed']:raise RuntimeError('expected archived convergence failure')
 result={'schema':'pressure-reservoir-compressibility-refinement-v1','first_study_sha256':common.sha(first),'passed':all(gates.values()),'checks':gates,'rows':rows,'issues':issues,
   'comparisons':comparisons,'sensitivity':sensitivity,'reference_sha256':common.sha(REF),'prior_sha256':common.sha(PREV/'results.json'),
   'source_sha256':hashes,'binary_sha256':common.sha(exe),'build':build,'wall_s':time.monotonic()-start,'original_campaign_failed':True,'clinical_acceptance':False}
 (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':gates,'sensitivity':sensitivity}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
