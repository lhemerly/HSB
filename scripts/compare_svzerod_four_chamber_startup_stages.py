#!/usr/bin/env python3
"""Compare the published first cycle at default solver stages and endpoints."""
import argparse
import json
import math
from pathlib import Path
import subprocess

from run_svzerod_four_chamber import CASE_SHA, MODULE_SHA, digest
from compare_svzerod_four_chamber_matched import parse_model, compare
from compare_svzerod_four_chamber_30_cycles import read_external_full
from compare_svzerod_four_chamber_stages import read_heart, stage_comparison, DENSE
from diagnose_svzerod_four_chamber_default_stages import stage_report

INTERVALS=688


def validate_recorded_initial(text,volumes,flows):
    numbers=[float(v) for v in text.split()]
    if len(numbers)!=67 or len(volumes)!=10 or len(flows)!=6 or any(not math.isfinite(v) for v in numbers+volumes+flows):
        raise ValueError('invalid recorded Heart input')
    difference=max(abs(a-b)/max(1.,abs(b)) for a,b in zip(volumes+flows,numbers[-16:]))
    if difference>1e-14:raise ValueError('recorded initial state differs from fixture input')
    return difference


def window_metrics(external,heart,full_metrics,cut):
    if len(external)!=INTERVALS+1 or len(heart)!=DENSE+1 or not 0<=cut<INTERVALS:
        raise ValueError('invalid window')
    factor=DENSE//INTERVALS;result={}
    for name,metric in full_metrics.items():
        stage=endpoint=0.
        for i in range(cut+1,INTERVALS+1):
            old,new=external[i-1][name],external[i][name]
            stage=max(stage,abs(old+(2/3)*(new-old)-heart[i*factor-factor//3][name]))
            endpoint=max(endpoint,abs(new-heart[i*factor][name]))
        result[name]={'stage_max_normalized':stage/metric['scale'],
                      'endpoint_max_normalized':endpoint/metric['scale']}
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path);p.add_argument('module',type=Path);p.add_argument('heart',type=Path)
    p.add_argument('thirty_cycle_directory',type=Path);p.add_argument('new_output_directory',type=Path);args=p.parse_args()
    root=Path(__file__).resolve().parent.parent;casepath=args.source/'tests/cases/piecewise_Chamber_and_Valve.json'
    receiptpath=root/'docs/evidence/svzerod-four-chamber-30-cycle.json';receipt=json.loads(receiptpath.read_text())
    if digest(casepath)!=CASE_SHA or digest(args.module)!=MODULE_SHA or receipt['status']!='failed':raise SystemExit('source or study identity mismatch')
    for name in ('external-full.csv','external-case.json','heart-tight.csv','heart-input.txt'):
        if digest(args.thirty_cycle_directory/name)!=receipt['artifact_sha256'][name]:raise SystemExit('30-cycle artifact mismatch: '+name)
    case=json.loads(casepath.read_text());config=json.loads((args.thirty_cycle_directory/'external-case.json').read_text())
    expected=json.loads(json.dumps(case));expected['simulation_parameters']['output_all_cycles']=True
    if config!=expected:raise SystemExit('external input differs from published protocol')
    model=parse_model(case);external_all=read_external_full(args.thirty_cycle_directory/'external-full.csv',model)
    external=external_all[:INTERVALS+1];del external_all
    prior,prior_raw=read_heart(args.thirty_cycle_directory/'heart-tight.csv',model,INTERVALS,30,0)
    first_prior=prior[:INTERVALS+1];initial_v,initial_q=prior_raw[0]
    heart_input=(args.thirty_cycle_directory/'heart-input.txt').read_text()
    initial_difference=validate_recorded_initial(heart_input,initial_v,initial_q)
    out=args.new_output_directory.resolve();out.mkdir();(out/'heart-input.txt').write_text(heart_input)
    runs={}
    for mode in ('standard','tight'):
        csvpath=out/f'heart-{mode}.csv'
        with csvpath.open('w') as target,(out/f'heart-{mode}.log').open('w') as log:
            subprocess.run([str(args.heart.resolve()),str(DENSE),mode,'1'],input=heart_input,text=True,
                           stdout=target,stderr=log,check=True,timeout=600)
        runs[mode]=read_heart(csvpath,model,DENSE,1,0)
    standard,_=runs['standard'];tight,raw=runs['tight'];factor=DENSE//INTERVALS
    refinement=compare(standard,tight);prior_comparison=compare(first_prior,tight[::factor])
    drift=max(abs(sum(v)-sum(raw[0][0])) for v,_ in raw)/sum(raw[0][0])
    metrics=stage_comparison(external,tight,INTERVALS,DENSE)
    windows={str(cut):window_metrics(external,tight,metrics,cut) for cut in (0,1,4,8,16,64)}
    groups={name:[(i*model['period']/INTERVALS,row[name]) for i,row in enumerate(external)] for name in external[0]}
    source_stages=stage_report(groups,case,INTERVALS)
    valve_stage=max(v['maximum_stage_residual']/v['pressure_scale'] for v in source_stages['valves'].values())
    result={'schema':'heart-svzerod-four-chamber-startup-stage-v1',
        'scope':'first-cycle startup and stage diagnostic informed by prior results; not clinical validation',
        'source_case_sha256':CASE_SHA,'external_module_sha256':MODULE_SHA,
        'thirty_cycle_receipt_sha256':digest(receiptpath),'external_trajectory_sha256':digest(args.thirty_cycle_directory/'external-full.csv'),
        'prior_heart_sha256':digest(args.thirty_cycle_directory/'heart-tight.csv'),
        'heart_binary_sha256':digest(args.heart),'script_sha256':digest(Path(__file__)),
        'heart_intervals':DENSE,'external_intervals':INTERVALS,'alpha_f':2/3,
        'recorded_input_vs_trajectory_initial_max_normalized_difference':initial_difference,
        'initial_external_vs_heart':compare([external[0]],[tight[0]]),'fields':metrics,'windows':windows,
        'source_stage_diagnostics':source_stages,'maximum_normalized_valve_stage_residual':valve_stage,
        'heart_tolerance_refinement':refinement,'heart_first_cycle_comparison':prior_comparison,
        'heart_volume_relative_drift':drift}
    result['predeclared_checks']={
        'heart_tolerance_refinement':max(v['max_normalized'] for v in refinement.values())<1e-4,
        'heart_first_cycle_reproduction':max(v['max_normalized'] for v in prior_comparison.values())<1e-4,
        'heart_volume_conservation':math.isfinite(drift) and drift<1e-8,
        'external_valve_stage_constraints':valve_stage<1e-8,
        'all_first_cycle_stage_fields':max(v['stage_max_normalized'] for v in metrics.values())<.02,
        'stage_fields_after_16_steps':max(v['stage_max_normalized'] for v in windows['16'].values())<.02}
    result['artifact_sha256']={p.name:digest(p) for p in sorted(out.iterdir()) if p.is_file()}
    with (out/'audit.json').open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['predeclared_checks'],sort_keys=True))
    if not all(result['predeclared_checks'].values()):raise SystemExit('startup stage comparison failed; see audit')


if __name__=='__main__':main()
