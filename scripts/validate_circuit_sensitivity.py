#!/usr/bin/env python3
"""Audit scenario envelopes from raw synthetic circuit trajectories."""
import argparse
import json
import math
import shutil
import time
from pathlib import Path

import numpy as np
import validate_synthetic_shunt as common


def pressure(compartment,t,v):
    law=compartment['pressure_law'];stress=v-compartment['unstressed_volume_m3']
    if law['kind']=='vascular':return law['reference_pressure_pa']+stress/law['compliance_m3_per_pa']
    phase=(t/law['period_s']-law['phase'])%1.
    active=math.sin(math.pi*phase/law['active_fraction'])**2 if phase<law['active_fraction'] else 0.
    return (law['minimum_elastance_pa_per_m3']+(law['maximum_elastance_pa_per_m3']-law['minimum_elastance_pa_per_m3'])*active)*stress


def reconstruct(manifest,scenario,run,candidate):
    trace=run['data']['trajectory'];times=np.asarray(trace['times_seconds']);vol=np.asarray(trace['volumes_m3']);q=np.asarray(trace['cumulative_transfer_m3'])
    start=1+manifest['plan']['samples_per_cycle'];end=len(times)-1
    closure=candidate is not None and candidate['restriction']['kind']=='closed' and candidate['connection_index']==8
    flow=0. if closure else (q[end,8]-q[start,8])/(times[end]-times[start])
    values={'shunt_mean_flow':float(flow),'lv_sampled_peak_pressure':max(pressure(scenario['compartments'][0],times[j],vol[j,0]) for j in range(start,end+1)),
        'rv_sampled_peak_pressure':max(pressure(scenario['compartments'][4],times[j],vol[j,4]) for j in range(start,end+1)),
        'lv_final_volume':float(vol[end,0])}
    return values


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    paths=[Path(p) for p in ('docs/circuit-sensitivity-plan.md','HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock',
       'examples/synthetic-circuit-manifest.json','examples/synthetic-circuit-sensitivity.json','scripts/validate_circuit_sensitivity.py',
       'scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-0d','hemo-research'):
        paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    commands={}
    def run(name,cmd):
        row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);commands[name]=row
        if row['exit_code'] or not row['resource_passed']:raise RuntimeError(name+' failed')
    run('build',['cargo','+1.99.0','build','--release','-p','hemo-research','--offline','--locked'])
    exe=out/'hemo-research';shutil.copy2('target/release/hemo-research',exe)
    manifest_path=Path('examples/synthetic-circuit-manifest.json');selection_path=Path('examples/synthetic-circuit-sensitivity.json')
    bundle=out/'bundle';output=out/'sensitivity.json'
    run('comparison',[str(exe),'run',str(manifest_path),str(bundle)])
    run('sensitivity',[str(exe),'sensitivity',str(bundle),str(selection_path),str(output)])
    manifest=json.loads(manifest_path.read_text());report=json.loads((bundle/'report.json').read_text());result=json.loads(output.read_text())
    checks={'identity':result['scenario_ids']==[s['id'] for s in manifest['scenarios']] and len(result['candidates'])==2,
       'source_unchanged':all(common.sha(p)==h for p,h in hashes.items()),
       'provenance':result['provenance']=={'manifest_sha256':common.sha(manifest_path),'report_sha256':common.sha(bundle/'report.json'),
         'selection_sha256':common.sha(selection_path),'executable_sha256':common.sha(exe)}}
    rows=[];tolerances={'shunt_mean_flow':1e-12,'lv_sampled_peak_pressure':1e-8,'rv_sampled_peak_pressure':1e-8,'lv_final_volume':1e-12}
    for ci,candidate in enumerate(manifest['candidates']):
        for mi,metric in enumerate(result['candidates'][ci]['metrics']):
            key=metric['metric']['id'];values=[];errs=[]
            for si,scenario in enumerate(manifest['scenarios']):
                run=report['scenarios'][si];base=reconstruct(manifest,scenario,run['baseline'],None)
                test=reconstruct(manifest,scenario,run['candidates'][ci]['outcome'],candidate)
                diff=test[key]-base[key];pair=metric['scenario_pairs'][si];values.append((diff,scenario['id']))
                errs.append(max(abs(pair['baseline']-base[key]),abs(pair['candidate']-test[key]),abs(pair['difference']-diff)))
            env=metric['paired_difference_envelope'];low=min(values,key=lambda x:x[0]);high=max(values,key=lambda x:x[0])
            passed=(metric['complete'] and max(errs)<=tolerances[key] and abs(env['minimum']-low[0])<=tolerances[key]
                and abs(env['maximum']-high[0])<=tolerances[key] and env['minimum_scenario_id']==low[1] and env['maximum_scenario_id']==high[1])
            rows.append({'candidate':candidate['id'],'metric':key,'passed':bool(passed),'max_error':max(errs),'tolerance':tolerances[key],
                'minimum':low[0],'minimum_scenario_id':low[1],'maximum':high[0],'maximum_scenario_id':high[1]})
    checks['independent_traces']=len(rows)==8 and all(r['passed'] for r in rows)
    check=common.execute([str(exe),'sensitivity',str(bundle),str(selection_path),str(output)],out/'overwrite.stdout',out/'overwrite.stderr',start+1800)
    checks['overwrite_rejected']=check['exit_code']!=0 and check['resource_passed'];commands['overwrite']=check
    result_record={'schema':'circuit-sensitivity-validation-v1','passed':all(checks.values()),'checks':checks,'rows':rows,
       'source_sha256':hashes,'binary_sha256':common.sha(exe),'output_sha256':common.sha(output),'report_sha256':common.sha(bundle/'report.json'),
       'commands':commands,'wall_s':time.monotonic()-start,'clinical_acceptance':False,'patient_data':False}
    (out/'results.json').write_text(json.dumps(result_record,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':result_record['passed'],'checks':checks,'rows':rows}),flush=True)
    return result_record['passed']


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    raise SystemExit(0 if main(args.output) else 2)
