#!/usr/bin/env python3
"""Matched f32/f64 diagnostic of the fixed synthetic channel-reservoir cases."""
import argparse,json,math,shutil,time
from pathlib import Path
import validate_synthetic_shunt as common

BASE=Path('data/direct-flow-validation/pressure-reservoir-initialization-followup-v1')
REF=Path('data/direct-flow-validation/pressure-reservoir-reference-v1/results.json')
STEPS=(363,726,1452)
def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    prior=json.loads((BASE/'results.json').read_text());ref=json.loads(REF.read_text())
    if prior['passed'] or common.sha(REF)!=prior['reference_sha256']:raise RuntimeError('frozen campaign/reference mismatch')
    priorrows={x['name']:x for x in prior['rows']};refs={(x['n'],x['steps']):x for x in ref['cases']}
    paths=[Path(x) for x in ('docs/pressure-reservoir-precision-diagnostic-plan.md','docs/pressure-reservoir-initialization-followup-plan.md',
      'HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','scripts/diagnose_pressure_reservoir_precision.py',
      'scripts/validate_synthetic_shunt.py')]
    paths.extend(x for name in ('hemo-core','hemo-solver-3d') for x in (Path('crates')/name).rglob('*') if x.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    cmd=['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--example','pressure_reservoir_f64','--locked','--offline']
    build=common.execute(cmd,out/'build.stdout',out/'build.stderr',start+1800)
    if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build')
    binary=out/'pressure-reservoir-f64';shutil.copy2('target/release/examples/pressure_reservoir_f64',binary)
    rows=[];data={};issues=[]
    for steps in STEPS:
        name=f'coupled-16-{steps}';old=priorrows[name];src=BASE/name
        if not old['passed'] or common.sha(src/'initial.f32')!=old['initial_sha256'] or common.sha(src/'report.json')!=old['report_sha256']:raise RuntimeError('frozen data')
        row=common.execute([str(binary),str(src/'initial.f32'),str(steps),str(out/name)],out/(name+'.stdout'),out/(name+'.stderr'),start+1800);row['name']=name
        if row['exit_code'] or not row['resource_passed']:
            row['passed']=False;issues.append('run '+name);rows.append(row);continue
        new=json.loads((out/name/'report.json').read_text());before=json.loads((src/'report.json').read_text());recs=new['records'];oldrecs=before['records'];case=refs[16,steps]
        ps=case['initial_pressure_difference_pa'];qs=case['reference_flow_scale_m3_s'];dt=.2/steps
        def dp(r):return r['pressure_pa'][0]-r['pressure_pa'][1]
        def q64(r,side):return r[side+'_outward_mass_kg']/1060/dt
        def q32(r,side):return r[side+'_outward_nominal_m3_s']
        indices=range(steps//363-1,steps,steps//363)
        perror=max(abs(dp(recs[k])-dp(oldrecs[k]))/ps for k in indices)
        qerror=max(abs(q64(recs[k],side)-q32(oldrecs[k],side))/qs for k in indices for side in ('inlet','outlet'))
        samples=[]
        for phase in case['modes_64_steps_32000']:
            k=phase['step']-1;r=recs[k];oldr=oldrecs[k]
            samples.append({'step':k+1,'pressure_difference_pa':dp(r),'f32_pressure_difference_pa':dp(oldr),
              'reference_pressure_difference_pa':phase['pressure_difference_pa'],'outlet_flow_m3_s':q64(r,'outlet'),
              'f32_outlet_flow_m3_s':q32(oldr,'outlet'),'reference_midpoint_flow_m3_s':phase['midpoint_flow_m3_s']})
        m={'common_time_pressure_difference_max':perror,'common_time_flow_difference_max':qerror,
           'phase_pressure_difference_max':max(abs(x['pressure_difference_pa']-x['f32_pressure_difference_pa'])/ps for x in samples),
           'phase_flow_difference_max':max(abs(x['outlet_flow_m3_s']-x['f32_outlet_flow_m3_s'])/qs for x in samples),
           'max_global_mass_relative':max(abs(x['global_mass_residual_kg'])/new['initial_total_mass_kg'] for x in recs),
           'max_mach':max(x['maximum_mach'] for x in recs),'samples':samples}
        checks={'steps':len(recs)==steps,'finite_positive':all(all(math.isfinite(v) and v>0 for v in x['volume_m3']) for x in recs),
          'mass':m['max_global_mass_relative']<=1e-9,'mach':m['max_mach']<=.15,
          'phase_consistency':m['phase_pressure_difference_max']<=.005 and m['phase_flow_difference_max']<=.005}
        row.update({'passed':all(checks.values()),'checks':checks,'metrics':m,'report_sha256':common.sha(out/name/'report.json'),
          'final_sha256':common.sha(out/name/'final.f64'),'initial_sha256':old['initial_sha256']});rows.append(row);data[steps]=m
        if not row['passed']:issues.append('checks '+name)
        print(json.dumps({'name':name,'passed':row['passed'],'metrics':{k:v for k,v in m.items() if k!='samples'}}),flush=True)
    sensitivity={}
    if len(data)==3:
        ps=refs[16,363]['initial_pressure_difference_pa'];qs=refs[16,363]['reference_flow_scale_m3_s']
        p=[abs(data[a]['samples'][-1]['pressure_difference_pa']-data[b]['samples'][-1]['pressure_difference_pa'])/ps for a,b in ((363,726),(726,1452))]
        q=[abs(data[a]['samples'][-1]['outlet_flow_m3_s']-data[b]['samples'][-1]['outlet_flow_m3_s'])/qs for a,b in ((363,726),(726,1452))]
        sensitivity={'pressure_differences':p,'pressure_trend':p[1]<=.02 and p[1]<=p[0],
          'flow_differences':q,'flow_trend':q[1]<=.02 and q[1]<=q[0]}
    checks={'complete':len(rows)==3 and all(x['passed'] for x in rows),'source_unchanged':all(common.sha(p)==h for p,h in hashes.items()),
      'resources':time.monotonic()-start<=1800 and sum(x.stat().st_size for x in out.rglob('*') if x.is_file())<=1024**3}
    result={'schema':'pressure-reservoir-precision-diagnostic-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'rows':rows,
       'sensitivity':sensitivity,'reference_sha256':common.sha(REF),'prior_sha256':common.sha(BASE/'results.json'),
       'source_sha256':hashes,'binary_sha256':common.sha(binary),'build':build,'wall_s':time.monotonic()-start,
       'original_campaign_failed':not prior['passed'],'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':result['passed'],'checks':checks,'sensitivity':sensitivity,'issues':issues}),flush=True)
    return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
