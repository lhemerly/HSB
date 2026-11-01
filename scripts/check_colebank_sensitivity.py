#!/usr/bin/env python3
"""Post-hoc time-step and finite-valve-resistance sensitivity for the mouse pilot."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

FIELDS = {'plv_mmHg':'pressure:left_ventricle:aortic', 'pao_mmHg':'pressure:aortic:aorta', 'vlv_uL':'Vc:left_ventricle'}

def read_run(path):
    execution = json.loads((path/'execution.json').read_text())
    if hashlib.sha256((path/'case.json').read_bytes()).hexdigest() != execution['case_sha256'] or hashlib.sha256((path/'output.csv').read_bytes()).hexdigest() != execution['result']['csv_sha256']:
        raise ValueError('run identity mismatch')
    data = {f: [] for f in FIELDS.values()}
    with (path/'output.csv').open(newline='') as fp:
        for row in csv.DictReader(fp):
            t = float(row['time'])
            if row['name'] in data and t >= 29*.11 - 1e-10:
                value = float(row['y'])
                if not math.isfinite(value):
                    raise ValueError('non-finite solver value')
                data[row['name']].append((t, value))
    return execution, data

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['baseline','fine','valve','result']:
        parser.add_argument(name, type=Path)
    args=parser.parse_args()
    if args.result.exists():
        raise ValueError('result exists')
    be, base=read_run(args.baseline)
    fe, fine=read_run(args.fine)
    ve, valve=read_run(args.valve)
    if not all(e['status']=='passed' for e in (be, fe, ve)):
        raise ValueError('solver failed')
    cases=[json.loads((path/'case.json').read_text()) for path in (args.baseline,args.fine,args.valve)]
    if len({e['solver_sha256'] for e in (be,fe,ve)}) != 1:
        raise ValueError('different solver executables')
    expected_fine=json.loads(json.dumps(cases[0])); expected_fine['simulation_parameters']['number_of_time_pts_per_cardiac_cycle']=801
    expected_valve=json.loads(json.dumps(cases[0])); expected_valve['valves'][0]['params']['Rmax']=1000; expected_valve['valves'][1]['params']['Rmax']=1000
    if cases[1] != expected_fine or cases[2] != expected_valve:
        raise ValueError('unexpected sensitivity case changes')
    result={'status':'computed', 'scope':'post-hoc sensitivity on one model; not a prespecified acceptance test', 'solver_sha256':be['solver_sha256'], 'metrics':{}}
    for name, field in FIELDS.items():
        a, b, c = base[field], fine[field][::2], valve[field]
        if len(a)!=401 or len(b)!=401 or len(c)!=401 or max(abs(x[0]-y[0]) for x,y in zip(a,b))>1e-8 or max(abs(x[0]-y[0]) for x,y in zip(a,c))>1e-8:
            raise ValueError('unmatched sample times')
        result['metrics'][name]={'400_vs_800_intervals_max_abs':max(abs(x[1]-y[1]) for x,y in zip(a,b)), 'closed_R_100_vs_1000_max_abs':max(abs(x[1]-y[1]) for x,y in zip(a,c))}
    args.result.write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__': main()
