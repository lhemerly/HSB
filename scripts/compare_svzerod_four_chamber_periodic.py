#!/usr/bin/env python3
"""Compare Heart's warm-started cycle to the pinned published default output."""
import argparse
import json
import math
from pathlib import Path
import subprocess

from run_svzerod_four_chamber import CASE_SHA, MODULE_SHA, REFERENCE_SHA, digest, read_csv
from compare_svzerod_four_chamber_matched import (parse_model, initial_state, serialize_input,
                                                  read_heart, compare, conservation)


def external_rows(path,model,intervals):
    groups,_=read_csv(path,intervals+1)
    for name,values in groups.items():
        if any(abs(t-i*model['period']/intervals)>1e-9 for i,(t,_) in enumerate(values)):
            raise ValueError('external time grid: '+name)
    return [{name:groups[name][i][1] for name in groups} for i in range(intervals+1)]


def cycle_indicator(rows):
    if len(rows)<2:raise ValueError('cycle samples')
    return {name:abs(rows[-1][name]-rows[0][name])/max(1.,*(abs(row[name]) for row in rows))
            for name in rows[0]}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path);p.add_argument('module',type=Path);p.add_argument('heart',type=Path)
    p.add_argument('baseline_directory',type=Path);p.add_argument('new_output_directory',type=Path)
    args=p.parse_args();root=Path(__file__).resolve().parent.parent
    case_path=args.source/'tests/cases/piecewise_Chamber_and_Valve.json'
    reference_path=args.source/'tests/cases/results/result_piecewise_Chamber_and_Valve.json'
    receipt_path=root/'docs/evidence/svzerod-four-chamber-baseline.json'
    receipt=json.loads(receipt_path.read_text())
    if (digest(case_path)!=CASE_SHA or digest(reference_path)!=REFERENCE_SHA or digest(args.module)!=MODULE_SHA
            or receipt['status']!='passed' or not all(receipt['checks'].values())):
        raise SystemExit('pinned source, module or baseline receipt mismatch')
    case=json.loads(case_path.read_text());model=parse_model(case)
    for label,intervals in [('published',688),('fine',1376)]:
        csvpath=args.baseline_directory/f'{label}.csv';configpath=args.baseline_directory/f'{label}-case.json'
        if (digest(csvpath)!=receipt['artifacts_sha256'][f'{label}.csv']
                or digest(configpath)!=receipt['artifacts_sha256'][f'{label}-case.json']):
            raise SystemExit('baseline artifact hash mismatch')
        expected=json.loads(json.dumps(case));expected['simulation_parameters']['number_of_time_pts_per_cardiac_cycle']=intervals+1
        if json.loads(configpath.read_text())!=expected:raise SystemExit('baseline configuration differs from published protocol')
    out=args.new_output_directory.resolve();out.mkdir()
    result={'schema':'heart-svzerod-four-chamber-periodic-v1',
        'scope':'warm-started final-cycle comparison with published default solver outputs; not equal startup or clinical validation',
        'source_case_sha256':CASE_SHA,'external_module_sha256':MODULE_SHA,'published_reference_sha256':REFERENCE_SHA,
        'baseline_receipt_sha256':digest(receipt_path),'heart_binary_sha256':digest(args.heart),
        'script_sha256':digest(Path(__file__)),'heart_cycles':3,'heart_intervals_per_cycle':2752,'runs':[]}
    for label,intervals in [('published',688),('fine',1376)]:
        ext_path=args.baseline_directory/f'{label}.csv';external=external_rows(ext_path,model,intervals)
        volumes,flows=initial_state(model,external[0]);heart_input=serialize_input(model,volumes,flows)
        (out/f'{label}-heart-input.txt').write_text(heart_input)
        results={}
        for mode in ('standard','tight'):
            csvpath=out/f'{label}-heart-{mode}.csv'
            with csvpath.open('w') as target,(out/f'{label}-heart-{mode}.log').open('w') as log:
                subprocess.run([str(args.heart.resolve()),'2752',mode],input=heart_input,text=True,
                               stdout=target,stderr=log,check=True,timeout=600)
            results[mode]=read_heart(csvpath,model,2752)
        standard,_=results['standard'];tight,raw=results['tight'];last=tight[2*2752:]
        if len(last)!=2753:raise ValueError('Heart last-cycle sample count')
        prior=tight[2752:2*2752+1];aligned=last[::2752//intervals]
        if len(aligned)!=len(external):raise ValueError('aligned sample count')
        initial=compare([external[0]],[tight[0]])
        heart_refinement=compare(standard,tight)
        heart_periodicity=compare(prior,last)
        ext_comparison=compare(external,aligned)
        drift=max(abs(sum(v)-sum(raw[0][0])) for v,_ in raw)/sum(raw[0][0])
        if not math.isfinite(drift):raise ValueError('nonfinite Heart volume drift')
        result['runs'].append({'label':label,'external_intervals_per_cycle':intervals,
            'external_csv_sha256':digest(ext_path),'initial_dynamic_volumes':volumes,'initial_dynamic_flows':flows,
            'initial_external_vs_heart':initial,'heart_tolerance_refinement':heart_refinement,
            'heart_final_two_cycle_difference':heart_periodicity,'heart_volume_relative_drift':drift,
            'external_final_cycle':cycle_indicator(external),'external_conservation':conservation(external,model),
            'external_vs_final_heart_cycle':ext_comparison})
    runs=result['runs'];result['predeclared_checks']={
        'heart_tolerance_refinement':all(max(v['max_normalized'] for v in r['heart_tolerance_refinement'].values())<1e-4 for r in runs),
        'heart_final_cycles':all(max(v['max_normalized'] for v in r['heart_final_two_cycle_difference'].values())<.01 for r in runs),
        'finest_external_comparison':max(v['max_normalized'] for v in runs[-1]['external_vs_final_heart_cycle'].values())<.02,
        'volume_conservation':all(r['heart_volume_relative_drift']<1e-8 and r['external_conservation']['relative_volume_drift']<1e-8 for r in runs),
        'external_flow_continuity':all(r['external_conservation']['flow_balance_normalized']<1e-8 for r in runs)}
    result['artifact_sha256']={p.name:digest(p) for p in sorted(out.iterdir()) if p.is_file()}
    with (out/'audit.json').open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['predeclared_checks'],sort_keys=True))
    if not all(result['predeclared_checks'].values()):raise SystemExit('comparison failed; see audit')


if __name__=='__main__':main()
