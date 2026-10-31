#!/usr/bin/env python3
"""Compare default generalized-alpha stage and endpoint with aligned Heart times."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess

from run_svzerod_four_chamber import CASE_SHA, MODULE_SHA, digest
from compare_svzerod_four_chamber_matched import parse_model, serialize_input, fields, compare
from compare_svzerod_four_chamber_periodic import external_rows

DENSE=8256


def read_heart(path,model,intervals,cycles,retain_from):
    if path.stat().st_size>32*1024*1024:raise ValueError('Heart output size')
    output=[];raw=[]
    with path.open(newline='') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames!=['time']+[f'v{i}' for i in range(10)]+[f'q{i}' for i in range(6)]:raise ValueError('Heart header')
        count=0
        for i,row in enumerate(reader):
            if i>cycles*intervals or None in row or any(x is None for x in row.values()):raise ValueError('Heart row')
            t=float(row['time']);v=[float(row[f'v{j}']) for j in range(10)];q=[float(row[f'q{j}']) for j in range(6)]
            if not math.isfinite(t) or abs(t-i*model['period']/intervals)>1e-8 or any(not math.isfinite(x) for x in v+q):raise ValueError('Heart time or state')
            if i>=retain_from:output.append(fields(model,t,v,q));raw.append((v,q))
            count=i+1
    if count!=cycles*intervals+1:raise ValueError('Heart sample count')
    return output,raw


def stage_comparison(external,heart,intervals,dense):
    if dense%intervals or (dense//intervals)%3 or len(external)!=intervals+1 or len(heart)!=dense+1:
        raise ValueError('incompatible stage grid')
    factor=dense//intervals;names=set(external[0])
    if not names or any(set(row)!=names or any(not math.isfinite(v) for v in row.values()) for rows in (external,heart) for row in rows):
        raise ValueError('invalid comparison fields')
    result={}
    for name in sorted(names):
        endpoint=[];stage=[];reference=[]
        for i in range(1,intervals+1):
            old,new=external[i-1][name],external[i][name]
            hs=heart[i*factor-factor//3][name];he=heart[i*factor][name]
            endpoint.append(abs(new-he));stage.append(abs(old+(2/3)*(new-old)-hs));reference.extend((hs,he))
        scale=max(1.,*(abs(x) for x in reference))
        result[name]={'scale':scale,'endpoint_max_abs':max(endpoint),'stage_max_abs':max(stage),
                      'endpoint_max_normalized':max(endpoint)/scale,'stage_max_normalized':max(stage)/scale}
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path);p.add_argument('module',type=Path);p.add_argument('heart',type=Path)
    p.add_argument('baseline_directory',type=Path);p.add_argument('thirty_cycle_directory',type=Path);p.add_argument('new_output_directory',type=Path)
    args=p.parse_args();root=Path(__file__).resolve().parent.parent
    casepath=args.source/'tests/cases/piecewise_Chamber_and_Valve.json'
    baseline_path=root/'docs/evidence/svzerod-four-chamber-baseline.json'
    thirty_path=root/'docs/evidence/svzerod-four-chamber-30-cycle.json'
    baseline=json.loads(baseline_path.read_text());thirty=json.loads(thirty_path.read_text())
    if digest(casepath)!=CASE_SHA or digest(args.module)!=MODULE_SHA or thirty['status']!='failed':raise SystemExit('source or experiment identity mismatch')
    checks=thirty['predeclared_checks']
    if checks['original_grid_final_cycle_comparison'] or not all(v for k,v in checks.items() if k!='original_grid_final_cycle_comparison'):
        raise SystemExit('unexpected 30-cycle acceptance state')
    for label in ('published','fine'):
        if digest(args.baseline_directory/f'{label}.csv')!=baseline['artifacts_sha256'][f'{label}.csv']:
            raise SystemExit('external baseline artifact mismatch')
    prior_path=args.thirty_cycle_directory/'heart-tight.csv'
    if digest(prior_path)!=thirty['artifact_sha256']['heart-tight.csv']:raise SystemExit('Heart 30-cycle artifact mismatch')
    model=parse_model(json.loads(casepath.read_text()));prior,prior_raw=read_heart(prior_path,model,688,30,29*688)
    initial_v,initial_q=prior_raw[0];heart_input=serialize_input(model,initial_v,initial_q)
    out=args.new_output_directory.resolve();out.mkdir();(out/'heart-input.txt').write_text(heart_input)
    runs={}
    for mode in ('standard','tight'):
        csvpath=out/f'heart-{mode}.csv'
        with csvpath.open('w') as target,(out/f'heart-{mode}.log').open('w') as log:
            subprocess.run([str(args.heart.resolve()),str(DENSE),mode,'1'],input=heart_input,text=True,
                           stdout=target,stderr=log,check=True,timeout=600)
        runs[mode]=read_heart(csvpath,model,DENSE,1,0)
    standard,_=runs['standard'];tight,raw=runs['tight']
    refinement=compare(standard,tight);prior_comparison=compare(prior,tight[::DENSE//688])
    drift=max(abs(sum(v)-sum(raw[0][0])) for v,_ in raw)/sum(raw[0][0])
    result={'schema':'heart-svzerod-four-chamber-stage-comparison-v1',
        'scope':'stage-time diagnostic informed by prior failed published-grid comparison; not clinical validation',
        'source_case_sha256':CASE_SHA,'external_module_sha256':MODULE_SHA,
        'baseline_receipt_sha256':digest(baseline_path),'thirty_cycle_receipt_sha256':digest(thirty_path),
        'thirty_cycle_heart_sha256':digest(prior_path),'heart_binary_sha256':digest(args.heart),
        'script_sha256':digest(Path(__file__)),'alpha_f':2/3,'heart_intervals':DENSE,
        'heart_tolerance_refinement':refinement,'heart_previous_cycle_comparison':prior_comparison,
        'heart_volume_relative_drift':drift,'runs':[]}
    for label,intervals in [('published',688),('fine',1376)]:
        ext=external_rows(args.baseline_directory/f'{label}.csv',model,intervals)
        result['runs'].append({'label':label,'intervals_per_cycle':intervals,
            'external_csv_sha256':digest(args.baseline_directory/f'{label}.csv'),
            'fields':stage_comparison(ext,tight,intervals,DENSE)})
    published=result['runs'][0]['fields'];mitral=published['flow:left_atrium:mitral']
    result['predeclared_checks']={
        'heart_tolerance_refinement':max(v['max_normalized'] for v in refinement.values())<1e-4,
        'heart_previous_cycle':max(v['max_normalized'] for v in prior_comparison.values())<1e-4,
        'heart_volume_conservation':drift<1e-8,
        'published_mitral_stage_less_than_half_endpoint':mitral['stage_max_abs']<.5*mitral['endpoint_max_abs'],
        'published_all_stage_fields_below_0_02':max(v['stage_max_normalized'] for v in published.values())<.02}
    result['artifact_sha256']={p.name:digest(p) for p in sorted(out.iterdir()) if p.is_file()}
    with (out/'audit.json').open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['predeclared_checks'],sort_keys=True))
    if not all(result['predeclared_checks'].values()):raise SystemExit('stage comparison failed; see audit')


if __name__=='__main__':main()
