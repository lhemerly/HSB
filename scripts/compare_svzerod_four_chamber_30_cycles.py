#!/usr/bin/env python3
"""Compare a published four-chamber trajectory with a 30-cycle Heart run."""
import argparse
import collections
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys

from run_svzerod_four_chamber import CASE_SHA, MODULE_SHA, REFERENCE_SHA, digest
from compare_svzerod_four_chamber_matched import parse_model, initial_state, serialize_input, fields, compare, conservation
from compare_svzerod_four_chamber_periodic import external_rows

CYCLES=30
INTERVALS=688


def read_external_full(path,model):
    if path.stat().st_size>128*1024*1024:raise ValueError('external output size')
    groups=collections.defaultdict(list);csv.field_size_limit(4096)
    with path.open(newline='') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames!=['name','time','y']:raise ValueError('external header')
        for row in reader:
            if None in row or any(v is None for v in row.values()):raise ValueError('external row')
            t,y=float(row['time']),float(row['y']);values=groups[row['name']];i=len(values)
            if i>CYCLES*INTERVALS or not math.isfinite(t) or not math.isfinite(y) or abs(t-i*model['period']/INTERVALS)>1e-8:
                raise ValueError('external time or value')
            values.append(y)
    if len(groups)!=48 or any(len(v)!=CYCLES*INTERVALS+1 for v in groups.values()):raise ValueError('external shape')
    return [{name:values[i] for name,values in groups.items()} for i in range(CYCLES*INTERVALS+1)]


def read_heart_full(path,model):
    if path.stat().st_size>32*1024*1024:raise ValueError('Heart output size')
    output=[];raw=[]
    with path.open(newline='') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames!=['time']+[f'v{i}' for i in range(10)]+[f'q{i}' for i in range(6)]:raise ValueError('Heart header')
        for i,row in enumerate(reader):
            if i>CYCLES*INTERVALS or None in row or any(x is None for x in row.values()):raise ValueError('Heart row')
            t=float(row['time']);v=[float(row[f'v{j}']) for j in range(10)];q=[float(row[f'q{j}']) for j in range(6)]
            if not math.isfinite(t) or abs(t-i*model['period']/INTERVALS)>1e-8 or any(not math.isfinite(x) for x in v+q):
                raise ValueError('Heart time or state')
            output.append(fields(model,t,v,q));raw.append((v,q))
    if len(output)!=CYCLES*INTERVALS+1:raise ValueError('Heart sample count')
    return output,raw


def reference_error(actual,expected):
    if not actual or len(actual)!=len(expected) or set(actual[0])!=set(expected[0]):raise ValueError('baseline shape')
    return max(abs(a[k]-b[k])/(1.+abs(b[k])) for a,b in zip(actual,expected) for k in a)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path);p.add_argument('module',type=Path);p.add_argument('heart',type=Path)
    p.add_argument('baseline_directory',type=Path);p.add_argument('new_output_directory',type=Path);args=p.parse_args()
    root=Path(__file__).resolve().parent.parent
    case_path=args.source/'tests/cases/piecewise_Chamber_and_Valve.json'
    reference_path=args.source/'tests/cases/results/result_piecewise_Chamber_and_Valve.json'
    receipt_path=root/'docs/evidence/svzerod-four-chamber-baseline.json'
    receipt=json.loads(receipt_path.read_text());baseline=args.baseline_directory/'published.csv'
    if (digest(case_path)!=CASE_SHA or digest(reference_path)!=REFERENCE_SHA or digest(args.module)!=MODULE_SHA
            or digest(baseline)!=receipt['artifacts_sha256']['published.csv'] or receipt['status']!='passed'
            or not all(receipt['checks'].values())):raise SystemExit('pinned source, module or baseline mismatch')
    case=json.loads(case_path.read_text());settings=case['simulation_parameters']
    if (settings['number_of_cardiac_cycles']!=CYCLES or settings['number_of_time_pts_per_cardiac_cycle']!=INTERVALS+1
            or settings.get('rho_infty',.5)!=.5 or settings.get('steady_initial',True) is not True
            or settings.get('output_all_cycles',False) is not False):raise SystemExit('unexpected published settings')
    model=parse_model(case);out=args.new_output_directory.resolve();out.mkdir()
    external_case=json.loads(json.dumps(case));external_case['simulation_parameters']['output_all_cycles']=True
    inp=out/'external-case.json';ext_csv=out/'external-full.csv';inp.write_text(json.dumps(external_case,indent=2)+'\n')
    environment=dict(os.environ,PYTHONPATH=str(args.module.resolve().parent))
    with (out/'external.log').open('w') as log:
        subprocess.run([sys.executable,'-c','import svzerod; svzerod.run_simulation_cli()',str(inp),str(ext_csv)],
                       env=environment,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=600)
    external=read_external_full(ext_csv,model);archived=external_rows(baseline,model,INTERVALS)
    baseline_difference=reference_error(external[-(INTERVALS+1):],archived)
    volumes,flows=initial_state(model,external[0]);heart_input=serialize_input(model,volumes,flows)
    (out/'heart-input.txt').write_text(heart_input);runs={}
    for mode in ('standard','tight'):
        path=out/f'heart-{mode}.csv'
        with path.open('w') as target,(out/f'heart-{mode}.log').open('w') as log:
            subprocess.run([str(args.heart.resolve()),str(INTERVALS),mode,str(CYCLES)],input=heart_input,text=True,
                           stdout=target,stderr=log,check=True,timeout=900)
        runs[mode]=read_heart_full(path,model)
    standard,_=runs['standard'];tight,raw=runs['tight']
    initial_dynamic=max(abs(a-b)/max(1.,abs(b)) for a,b in zip(raw[0][0]+raw[0][1],volumes+flows))
    initial_fields=compare([external[0]],[tight[0]])
    refinement=compare(standard,tight)
    periodic=compare(tight[-(2*INTERVALS+1):-(INTERVALS)],tight[-(INTERVALS+1):])
    whole=compare(external,tight);final=compare(external[-(INTERVALS+1):],tight[-(INTERVALS+1):])
    heart_drift=max(abs(sum(v)-sum(raw[0][0])) for v,_ in raw)/sum(raw[0][0]);ext_conservation=conservation(external,model)
    result={'schema':'heart-svzerod-four-chamber-30-cycle-v1',
        'scope':'published external trajectory compared with Heart from derived dynamic state; unequal initial algebraic fields; not clinical validation',
        'source_case_sha256':CASE_SHA,'external_module_sha256':MODULE_SHA,'published_reference_sha256':REFERENCE_SHA,
        'baseline_receipt_sha256':digest(receipt_path),'baseline_csv_sha256':digest(baseline),
        'heart_binary_sha256':digest(args.heart),'script_sha256':digest(Path(__file__)),
        'external_change':'output_all_cycles set true; model, initialization, time grid and integrator unchanged',
        'intervals_per_cycle':INTERVALS,'cycles':CYCLES,'initial_volumes':volumes,'initial_inertial_flows':flows,
        'initial_dynamic_max_normalized_difference':initial_dynamic,'initial_external_vs_heart_fields':initial_fields,
        'external_last_cycle_vs_archived_max_normalized_difference':baseline_difference,
        'heart_tolerance_refinement':refinement,'heart_final_two_cycle_difference':periodic,
        'heart_volume_relative_drift':heart_drift,'external_conservation':ext_conservation,
        'external_vs_heart_full_trajectory':whole,'external_vs_heart_final_cycle':final}
    result['predeclared_checks']={
        'external_last_cycle_reproduces_archive':baseline_difference<1e-12,
        'initial_dynamic_state_matches_derived_values':initial_dynamic<1e-10,
        'heart_tolerance_refinement':max(v['max_normalized'] for v in refinement.values())<1e-4,
        'heart_final_cycles':max(v['max_normalized'] for v in periodic.values())<.01,
        'original_grid_final_cycle_comparison':max(v['max_normalized'] for v in final.values())<.02,
        'volume_conservation':heart_drift<1e-8 and ext_conservation['relative_volume_drift']<1e-8,
        'external_flow_continuity':ext_conservation['flow_balance_normalized']<1e-8}
    result['artifact_sha256']={p.name:digest(p) for p in sorted(out.iterdir()) if p.is_file()}
    (out/'audit.json').write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps(result['predeclared_checks'],sort_keys=True))
    if not all(result['predeclared_checks'].values()):raise SystemExit('comparison failed; see audit')


if __name__=='__main__':main()
