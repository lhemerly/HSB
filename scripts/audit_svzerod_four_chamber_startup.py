#!/usr/bin/env python3
"""Inspect the pinned four-chamber solver's post-steady-initialization state.

Exploratory numerical diagnostic, not a clinical or independent validation.
"""
import argparse
import collections
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

CASE_SHA='4a22fb645ea503e18950f14e30004ac135386e365ec299c96134db99ca9ce2b8'
MODULE_SHA='d95df5599ad50a3862a8b344524c006506b9eb5558d4f47814895cc305310eae'
PRESSURES={'right_atrium':'pressure:right_atrium:tricuspid',
           'right_ventricle':'pressure:right_ventricle:pulmonary',
           'left_atrium':'pressure:left_atrium:mitral',
           'left_ventricle':'pressure:left_ventricle:aortic'}
VALVES={'tricuspid':('right_atrium','pressure:tricuspid:right_ventricle'),
        'pulmonary':('right_ventricle','pressure:pulmonary:pul_artery'),
        'mitral':('left_atrium','pressure:mitral:left_ventricle'),
        'aortic':('left_ventricle','pressure:aortic:sys_artery')}


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def first_states(path, cycles, period):
    if path.stat().st_size>64*1024*1024:raise ValueError('output size limit')
    csv.field_size_limit(4096);groups=collections.defaultdict(list)
    with path.open(newline='') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames!=['name','time','y']:raise ValueError('output header')
        for row in reader:
            if None in row or any(v is None for v in row.values()):raise ValueError('malformed row')
            time,value=float(row['time']),float(row['y'])
            if not math.isfinite(time) or not math.isfinite(value):raise ValueError('nonfinite output')
            groups[row['name']].append((time,value))
    count=cycles*688+1
    if len(groups)!=48 or any(len(v)!=count for v in groups.values()):raise ValueError('output shape')
    for values in groups.values():
        if any(abs(t-i*period/688)>1e-9 for i,(t,_) in enumerate(values)):
            raise ValueError('output time grid')
    return {name:values[0][1] for name,values in groups.items()}


def residuals(case, values):
    chambers={x['name']:x for x in case['chambers']}
    valves={x['name']:x for x in case['valves']}
    if set(chambers)!=set(PRESSURES) or set(valves)!=set(VALVES):raise ValueError('unexpected fixture')
    result_chambers={}
    for name,key in PRESSURES.items():
        chamber=chambers[name]
        if chamber['activation_function']['type']!='piecewise_cosine' or chamber['activation_function']['contract_start']<=0:
            raise ValueError('expected inactive chamber at initial time')
        params=chamber['values'];volume=values['Vc:'+name];pressure=values[key]
        expected=params['Epass']*(volume-params['Vrest'])
        result_chambers[name]={'volume':volume,'reported_pressure':pressure,
                               'pressure_from_initial_law':expected,'reported_minus_law':pressure-expected}
    result_valves={}
    for name,(upstream,downstream_key) in VALVES.items():
        params=valves[name]['params'];up=values[PRESSURES[upstream]];down=values[downstream_key]
        flow=values[f'flow:{upstream}:{name}'];delta=up-down
        resistance=params['Rmin'] if delta>0 else params['Rmax']
        result_valves[name]={'pressure_difference':delta,'flow':flow,'resistance_at_endpoint':resistance,
                             'pressure_minus_resistive_drop':delta-resistance*flow}
    if any(not math.isfinite(x) for group in (result_chambers,result_valves)
           for fields in group.values() for x in fields.values()):raise ValueError('nonfinite residual')
    return result_chambers,result_valves


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path);parser.add_argument('module',type=Path);parser.add_argument('new_output_directory',type=Path)
    args=parser.parse_args()
    casepath=args.source/'tests/cases/piecewise_Chamber_and_Valve.json'
    if digest(casepath)!=CASE_SHA or digest(args.module)!=MODULE_SHA:raise SystemExit('fixture or module hash mismatch')
    case=json.loads(casepath.read_text());settings=case['simulation_parameters']
    if settings.get('steady_initial',True) is not True or settings['number_of_time_pts_per_cardiac_cycle']!=689:
        raise SystemExit('unexpected initial configuration')
    output=args.new_output_directory.resolve();output.mkdir()
    period=settings['cardiac_period'];env=dict(os.environ,PYTHONPATH=str(args.module.resolve().parent));states=[]
    for cycles in (1,2):
        config=json.loads(json.dumps(case));config['simulation_parameters']['number_of_cardiac_cycles']=cycles
        config['simulation_parameters']['output_all_cycles']=True
        inp=output/f'cycle-{cycles}-case.json';out=output/f'cycle-{cycles}.csv'
        inp.write_text(json.dumps(config,indent=2)+'\n')
        with (output/f'cycle-{cycles}.log').open('w') as log:
            subprocess.run([sys.executable,'-c','import svzerod; svzerod.run_simulation_cli()',str(inp),str(out)],
                           env=env,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=180)
        states.append(first_states(out,cycles,period))
    if states[0].keys()!=states[1].keys():raise SystemExit('startup variable set changed')
    max_change=max(abs(states[0][key]-states[1][key]) for key in states[0])
    chambers,valves=residuals(case,states[0])
    sources=['src/solve/Solver.cpp','src/solve/SimulationParameters.cpp','src/model/ActivationFunction.cpp',
             'src/model/LinearElastanceChamber.cpp','src/model/PiecewiseValve.cpp']
    result={'schema':'heart-svzerod-four-chamber-startup-v1','scope':'exploratory startup residuals; not external Heart comparison or clinical evidence',
            'source_commit':'62aecfece16302879257dc4b6a8a93ea19ebf19d','source_case_sha256':CASE_SHA,
            'external_module_sha256':MODULE_SHA,'script_sha256':digest(Path(__file__)),
            'source_sha256':{p:digest(args.source/p) for p in sources},
            'changes_from_published_case':'number_of_cardiac_cycles changed to 1 and 2; output_all_cycles set true',
            'startup_variable_count':len(states[0]),'one_vs_two_cycle_startup_max_difference':max_change,
            'chamber_residuals':chambers,'valve_endpoint_residuals':valves,
            'artifact_sha256':{p.name:digest(p) for p in sorted(output.iterdir()) if p.is_file()}}
    (output/'audit.json').write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'startup_max_difference':max_change,
        'max_chamber_residual':max(abs(x['reported_minus_law']) for x in chambers.values()),
        'max_valve_residual':max(abs(x['pressure_minus_resistive_drop']) for x in valves.values())},sort_keys=True))


if __name__=='__main__':main()
