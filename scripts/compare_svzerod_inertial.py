#!/usr/bin/env python3
"""Compare one synthetic closed inertial circuit with svZeroDSolver."""
import argparse
import collections
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

from compare_svzerod_chamber_valve import FIXTURE_SHA, MODULE_SHA, digest, max_errors, read_heart
from compare_svzerod_asymmetric import values as chamber_values


def values(t, volume, q):
    a, b, pa, pb, _, ba = chamber_values(t, volume)
    return (a, b, pa, pb, q, ba)


def reference(substeps):
    if substeps % 12_800:
        raise ValueError('reference step must divide output grid')
    h, a, q, result = 1. / substeps, 1.2, 0., []
    def rhs(t, a, q):
        v = values(t, a, q)
        return v[5] - q, (v[2] - v[3] - .5 * q) / .2
    for i in range(3 * substeps + 1):
        t = i * h
        if i % (substeps // 12_800) == 0: result.append(values(t, a, q))
        if i == 3 * substeps: break
        a1,q1 = rhs(t,a,q); a2,q2 = rhs(t+h/2,a+h*a1/2,q+h*q1/2)
        a3,q3 = rhs(t+h/2,a+h*a2/2,q+h*q2/2); a4,q4 = rhs(t+h,a+h*a3,q+h*q3)
        a += h * (a1 + 2*a2 + 2*a3 + a4) / 6
        q += h * (q1 + 2*q2 + 2*q3 + q4) / 6
    return result


def config_from_fixture(base):
    base['chambers'][0]['activation_function'].update(contract_duration=.12, relax_start=.12, relax_duration=.28)
    base['valves'] = [v for v in base['valves'] if v['name'] == 'BA']
    base['vessels'] = [{'vessel_id':0,'vessel_name':'AB','vessel_length':1.,
                        'zero_d_element_type':'BloodVessel',
                        'zero_d_element_values':{'R_poiseuille':.5,'C':0.,'L':.2}}]
    base['junctions'] = [
        {'junction_name':'Jin','junction_type':'NORMAL_JUNCTION','inlet_blocks':['A'],'outlet_blocks':['AB']},
        {'junction_name':'Jout','junction_type':'NORMAL_JUNCTION','inlet_blocks':['AB'],'outlet_blocks':['B']}]
    base['simulation_parameters']['rho_infty'] = 0.
    base['initial_condition'] = {'Vc:A':1.2, 'Vc:B':1.,
        'pressure:A:Jin':.7, 'pressure:Jin:AB':.7, 'pressure:AB:Jout':1., 'pressure:Jout:B':1.,
        'pressure:BA:A':.7, 'pressure:B:BA':1.,
        'flow:A:Jin':0., 'flow:Jin:AB':0., 'flow:AB:Jout':0., 'flow:Jout:B':0.,
        'flow:BA:A':.3, 'flow:B:BA':.3}
    return base


def read_external(path, intervals):
    variables = collections.defaultdict(list)
    if path.stat().st_size > 128*1024*1024: raise ValueError('external output limit')
    csv.field_size_limit(4096)
    with path.open(newline='') as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != ['name','time','y']: raise ValueError('external header')
        for row in reader:
            if None in row or any(value is None for value in row.values()): raise ValueError('malformed external row')
            t, y = float(row['time']), float(row['y'])
            if not math.isfinite(t) or not math.isfinite(y): raise ValueError('nonfinite external value')
            variables[row['name']].append((t,y))
    names = ['Vc:A','Vc:B','pressure:A:Jin','pressure:Jout:B','flow:Jin:AB','flow:B:BA',
             'flow:A:Jin','flow:AB:Jout','flow:Jout:B','flow:BA:A']
    for name in names:
        if len(variables[name]) != 3*intervals+1: raise ValueError('missing external variable: '+name)
        if any(abs(t-i/intervals)>1e-12 for i,(t,_) in enumerate(variables[name])): raise ValueError('external times')
    rows = [tuple(variables[name][i][1] for name in names[:6]) for i in range(3*intervals+1)]
    diffs = [max(abs(a[1]-b[1]) for a,b in zip(variables['flow:Jin:AB'],variables[name]))
             for name in ['flow:A:Jin','flow:AB:Jout','flow:Jout:B']]
    diffs.append(max(abs(a[1]-b[1]) for a,b in zip(variables['flow:B:BA'],variables['flow:BA:A'])))
    return rows,max(diffs)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('module',type=Path);parser.add_argument('heart',type=Path);parser.add_argument('new_output',type=Path)
    args=parser.parse_args()
    if args.new_output.exists(): raise SystemExit('refusing to overwrite output')
    root=Path(__file__).resolve().parent.parent
    fixture=root/'crates/hemo-solver-0d/tests/fixtures/svzerod-two-chamber.json'
    if digest(fixture)!=FIXTURE_SHA or digest(args.module)!=MODULE_SHA: raise SystemExit('fixture or solver hash mismatch')
    base=config_from_fixture(json.loads(fixture.read_text()))
    coarse,fine=reference(128_000),reference(256_000)
    result={'schema':'heart-svzerod-inertial-chamber-v1','scope':'synthetic zero-compliance inertial vessel control; no clinical validation',
            'fixture_sha256':FIXTURE_SHA,'external_module_sha256':MODULE_SHA,
            'heart_binary_sha256':digest(args.heart),'script_sha256':digest(Path(__file__)),
            'reference_substeps_per_cycle':[128_000,256_000], 'reference_max_errors':max_errors(coarse,fine),'runs':[]}
    env=dict(os.environ,PYTHONPATH=str(args.module.resolve().parent))
    with tempfile.TemporaryDirectory(prefix='heart-inertial-') as tmp:
        tmp=Path(tmp)
        for intervals in (1600,3200,6400,12_800):
            base['simulation_parameters']['number_of_time_pts_per_cardiac_cycle']=intervals+1
            inp,out=tmp/'case.json',tmp/'external.csv';inp.write_text(json.dumps(base))
            subprocess.run(['python3','-c','import svzerod; svzerod.run_simulation_cli()',str(inp),str(out)],env=env,check=True,timeout=180)
            external,continuity=read_external(out,intervals)
            proc=subprocess.run([str(args.heart.resolve()),str(intervals)],capture_output=True,text=True,check=True,timeout=180)
            heart=read_heart(proc.stdout,intervals);expected=fine[::12_800//intervals]
            result['runs'].append({'intervals_per_cycle':intervals,'external_config_sha256':digest(inp),
                'external_csv_sha256':digest(out),'heart_stdout_sha256':hashlib.sha256(proc.stdout.encode()).hexdigest(),
                'heart_vs_reference':max_errors(heart,expected),'external_vs_reference':max_errors(external,expected),
                'heart_vs_external':max_errors(heart,external),'external_flow_continuity':continuity,
                'heart_volume_error':max(abs(x[0]+x[1]-2.2) for x in heart),
                'external_volume_error':max(abs(x[0]+x[1]-2.2) for x in external)})
    runs=result['runs']
    result['predeclared_checks']={'reference_refinement':max(result['reference_max_errors'].values())<1e-8,
        'heart_matches_reference':all(max(r['heart_vs_reference'].values())<2e-7 for r in runs),
        'finest_external_matches_reference':max(runs[-1]['external_vs_reference'].values())<1e-4,
        'volume_conservation':all(max(r['heart_volume_error'],r['external_volume_error'])<1e-8 for r in runs),
        'external_connection_continuity':all(r['external_flow_continuity']<1e-8 for r in runs)}
    with args.new_output.open('x') as f: json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['predeclared_checks'],sort_keys=True))
    if not all(result['predeclared_checks'].values()): raise SystemExit('comparison failed; see output')


if __name__=='__main__': main()
