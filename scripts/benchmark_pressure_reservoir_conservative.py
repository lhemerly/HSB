#!/usr/bin/env python3
"""Live reservoir coupling with opt-in collision correction."""
import argparse
import json
import math
import shutil
import time
from pathlib import Path

import numpy as np
import validate_synthetic_shunt as common

REF=Path('data/direct-flow-validation/pressure-reservoir-reference-v1')
INITIAL=Path('data/direct-flow-validation/pressure-boundary-v2')
BASE=Path('data/direct-flow-validation/pressure-reservoir-initialization-followup-v1')
CASES=((8,91),(16,363),(32,1450),(16,726),(16,1452))


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    reference=json.loads((REF/'results.json').read_text());old=json.loads((INITIAL/'results.json').read_text()); baseline=json.loads((BASE/'results.json').read_text()); baserows={r['name']:r for r in baseline['rows']}
    if baseline['passed'] or baseline['reference_sha256']!=common.sha(REF/'results.json'):raise RuntimeError('baseline')
    if not reference['passed'] or not old['passed']:raise RuntimeError('reference or initial case')
    for p,h in reference['source_sha256'].items():
        if common.sha(REF/'sources'/p)!=h or common.sha(Path(p))!=h:raise RuntimeError('reference source')
    paths=[Path(p) for p in ('docs/pressure-reservoir-coupling-plan.md','HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock',
       'scripts/benchmark_pressure_reservoir_conservative.py','scripts/validate_synthetic_shunt.py','docs/pressure-reservoir-initialization-followup-plan.md','docs/pressure-reservoir-conservative-collision-plan.md')]
    for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):
        paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel','--example','pressure_reservoir_benchmark','--locked','--offline']
    b=common.execute(build,out/'build.stdout',out/'build.stderr',start+1800)
    if b['exit_code'] or not b['resource_passed']:raise RuntimeError('build failed')
    exe=out/'pressure-reservoir';shutil.copy2('target/release/examples/pressure_reservoir_benchmark',exe)
    oldrows={r['name']:r for r in old['runs']};refs={(r['n'],r['steps']):r for r in reference['cases']};rows=[];issues=[];results={}
    for n,steps in CASES:
        name=f'coupled-{n}-{steps}';source=BASE/name/'initial.f32';baseline_report=BASE/name/'report.json';original=baserows[name]
        if common.sha(source)!=original['initial_sha256'] or common.sha(baseline_report)!=original['report_sha256']:raise RuntimeError('archived input hash')
        prior_record=json.loads(baseline_report.read_text());target=out/name;cmd=[str(exe),str(source),str(n),str(steps),str(target),'corrected']
        row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);row['name']=name
        if row['exit_code'] or not row['resource_passed'] or not (target/'report.json').exists():
            row['passed']=False;rows.append(row);issues.append('run '+name);continue
        report=json.loads((target/'report.json').read_text());records=report['records'];ref=refs[n,steps];phases=ref['modes_64_steps_32000'];
        qscale=ref['reference_flow_scale_m3_s'];pscale=ref['initial_pressure_difference_pa'];rho=report['density_kg_m3']
        pressure_error=[];flow_error=[];samples=[]
        for p in phases:
            record=records[p['step']-1];difference=record['pressure_pa'][0]-record['pressure_pa'][1];qin=-record['inlet_outward_nominal_m3_s'];qout=record['outlet_outward_nominal_m3_s']
            pressure_error.append(abs(difference-p['pressure_difference_pa'])/pscale)
            flow_error.append(max(abs(qin-p['midpoint_flow_m3_s']),abs(qout-p['midpoint_flow_m3_s']))/qscale)
            samples.append({'step':p['step'],'time_s':record['time_s'],'pressure_difference_pa':difference,'reference_pressure_difference_pa':p['pressure_difference_pa'],
                'inlet_m3_s':qin,'outlet_m3_s':qout,'reference_midpoint_m3_s':p['midpoint_flow_m3_s']})
        mass0=records[0]['channel_initial_mass_kg']+rho*sum(report['initial_volume_m3']);
        oldrecords=prior_record['records'];old_collision=math.fsum(x['collision_mass_change_kg'] for x in oldrecords);new_collision=math.fsum(x['collision_mass_change_kg'] for x in records)
        paired_p=max(abs((records[p['step']-1]['pressure_pa'][0]-records[p['step']-1]['pressure_pa'][1])-(oldrecords[p['step']-1]['pressure_pa'][0]-oldrecords[p['step']-1]['pressure_pa'][1]))/pscale for p in phases)
        paired_q=max(abs(records[p['step']-1][k]-oldrecords[p['step']-1][k])/qscale for p in phases for k in ('inlet_outward_nominal_m3_s','outlet_outward_nominal_m3_s'))
        total_drift=records[-1]['channel_final_mass_kg']+rho*sum(records[-1]['volume_m3'])-mass0
        checks={'initial':common.sha(target/'initial.f32')==common.sha(source) and report['initial_max_pressure_error_pa']<=1e-5 and report['initial_max_velocity_m_s']<=1e-12 and report['collision_mode']=='RestMassCorrection','steps':len(records)==steps,
          'collision_reduction':abs(new_collision)<=.1*abs(old_collision),'paired_reference':paired_p<=.01 and paired_q<=.01,
          'finite_positive':all(all(math.isfinite(v) and v>0 for v in x['volume_m3']) and x['channel_maximum_mach']<=.15 for x in records),
          'pressure_roundtrip':all(x['pressure_roundtrip_max_pa']<=1e-5 for x in records),
          'probe':all(x['probe_transfer_max_difference_kg']<=1e-13 for x in records),
          'channel_mass':all(abs(x['channel_mass_residual_kg'])/x['channel_initial_mass_kg']<=1e-8 for x in records),
          'global_mass':all(abs(x['global_mass_residual_kg'])/mass0<=1e-9 for x in records)}
        metrics={'maximum_pressure_error':max(pressure_error),'maximum_flow_error':max(flow_error),'samples':samples,
          'initial_max_pressure_error_pa':report['initial_max_pressure_error_pa'],'initial_max_velocity_m_s':report['initial_max_velocity_m_s'],
          'legacy_collision_kg':old_collision,'corrected_collision_kg':new_collision,'uncorrected_total_drift_kg':total_drift,
          'paired_pressure_max_normalized':paired_p,'paired_flow_max_normalized':paired_q,
          'max_pressure_roundtrip_pa':max(x['pressure_roundtrip_max_pa'] for x in records),
          'max_channel_mass_relative':max(abs(x['channel_mass_residual_kg'])/x['channel_initial_mass_kg'] for x in records),
          'max_global_mass_relative':max(abs(x['global_mass_residual_kg'])/mass0 for x in records)}
        row.update({'passed':all(checks.values()),'checks':checks,'metrics':metrics,'report_sha256':common.sha(target/'report.json'),
          'initial_sha256':common.sha(target/'initial.f32'),'final_sha256':common.sha(target/'final.f32')});rows.append(row);results[n,steps]=metrics
        print(json.dumps({'name':name,'passed':row['passed'],'pressure_error':metrics['maximum_pressure_error'],'flow_error':metrics['maximum_flow_error']}),flush=True)
        if not row['passed']:issues.append('checks '+name)
    gates={};d={}
    if len(results)==5:
        p=[results[k]['maximum_pressure_error'] for k in CASES[:3]];q=[results[k]['maximum_flow_error'] for k in CASES[:3]]
        ps=refs[16,363]['initial_pressure_difference_pa'];qs=refs[16,363]['reference_flow_scale_m3_s']
        def final(k):return results[k]['samples'][-1]
        d={'pressure':[abs(final((16,a))['pressure_difference_pa']-final((16,b))['pressure_difference_pa'])/ps for a,b in ((363,726),(726,1452))],
           'flow':[abs(final((16,a))['outlet_m3_s']-final((16,b))['outlet_m3_s'])/qs for a,b in ((363,726),(726,1452))]}
        gates={'fine_accuracy':p[-1]<=.1 and q[-1]<=.1,'pressure_refinement':p[0]>p[1]>p[2],
          'flow_refinement':q[0]>q[1]>q[2], 'pressure_sensitivity':d['pressure'][1]<=.02 and d['pressure'][1]<=d['pressure'][0],
          'flow_sensitivity':d['flow'][1]<=.02 and d['flow'][1]<=d['flow'][0]}
    else:gates={'complete':False}
    checks={'complete':len(rows)==5 and all(r['passed'] for r in rows),'gates':all(gates.values()),'source_unchanged':all(common.sha(p)==h for p,h in hashes.items()),
       'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
    result={'schema':'pressure-reservoir-conservative-collision-v1','baseline_failed_preserved':not baseline['passed'],
       'baseline_sha256':common.sha(BASE/'results.json'),'passed':all(checks.values()),'checks':checks,'gates':gates,'issues':issues,'rows':rows,'time_differences':d,
       'source_sha256':hashes,'binary_sha256':common.sha(exe),'build':b,'reference_sha256':common.sha(REF/'results.json'),
       'wall_s':time.monotonic()-start,'gpu_tested':False,'original_beltrami_still_failed':True,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'gates':gates,'time_differences':d,'issues':issues}),flush=True)
    return result['passed']


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
