#!/usr/bin/env python3
"""Preserve the frozen failed gate and evaluate a finer manufactured mesh."""
import argparse
import json
import math
import resource
import shutil
import time
from pathlib import Path

import validate_elasticity_refinement as initial
import validate_synthetic_shunt as common


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    archived=Path('data/elasticity-refinement-v1/results.json')
    prior=json.loads(archived.read_text())
    if prior['passed'] or prior['checks']['displacement_orders'] or [r['n'] for r in prior['cases']] != [2,4,8]:
        raise RuntimeError('unexpected original frozen result')
    paths=[Path(p) for p in ('docs/passive-elasticity-refinement-plan.md','docs/passive-elasticity-refinement-followup-plan.md',
        'HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','scripts/validate_synthetic_shunt.py',
        'scripts/validate_elasticity_refinement.py','scripts/validate_elasticity_refinement_fine.py')]
    for crate in ('hemo-core','hemo-geom','hemo-mechanics'):
        paths.extend(p for p in (Path('crates')/crate).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    build=['cargo','+1.99.0','build','--release','-p','hemo-mechanics','--example','elasticity_refinement','--locked','--offline']
    build_row=common.execute(build,out/'build.stdout',out/'build.stderr',start+1800)
    if build_row['exit_code'] or not build_row['resource_passed']:raise RuntimeError('build failed')
    exe=out/'elasticity-refinement';shutil.copy2('target/release/examples/elasticity_refinement',exe)
    run=common.execute([str(exe),'--fine'],out/'fixtures.json',out/'fixture.stderr',start+1800)
    if run['exit_code'] or not run['resource_passed']:raise RuntimeError('fixture failed')
    raw=json.loads((out/'fixtures.json').read_text());rows=[initial.audit(case) for case in raw['cases']]
    old=prior['cases'];keys=('l2_displacement_m','l2_stress_pa')
    replay=max(abs(row[k]-previous[k])/abs(previous[k]) for row,previous in zip(rows,old) for k in keys)
    displacement_order=math.log(rows[-2]['l2_displacement_m']/rows[-1]['l2_displacement_m'],2)
    stress_order=math.log(rows[-2]['l2_stress_pa']/rows[-1]['l2_stress_pa'],2)
    checks={'case_ids':[r['n'] for r in rows]==[2,4,8,16], 'replay':replay<=1e-9,
        'cases':all(all(r['checks'].values()) for r in rows), 'displacement_order':displacement_order>=1.5,
        'stress_order':stress_order>=0.8,'finest_displacement':rows[-1]['relative_l2_displacement']<=.05,
        'finest_stress':rows[-1]['relative_l2_stress']<=.2,
        'source_unchanged':all(common.sha(p)==h for p,h in hashes.items()),
        'audit_resources':time.monotonic()-start<=120 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<=2*1024*1024}
    result={'schema':'elasticity-manufactured-fine-v1','passed':all(checks.values()),'checks':checks,'cases':rows,
        'displacement_order_8_to_16':displacement_order,'stress_order_8_to_16':stress_order,
        'replay_max_relative_difference':replay,'prior_results_sha256':common.sha(archived),
        'prior_gate_passed':prior['passed'],'source_sha256':hashes,'binary_sha256':common.sha(exe),
        'build':build_row,'run':run,'audit_peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'wall_s':time.monotonic()-start,'patient_data':False,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':result['passed'],'checks':checks,'cases':rows,
        'displacement_order_8_to_16':displacement_order,'stress_order_8_to_16':stress_order}),flush=True)
    return result['passed']


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    raise SystemExit(0 if main(args.output) else 2)
