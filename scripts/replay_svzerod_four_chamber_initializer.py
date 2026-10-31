#!/usr/bin/env python3
"""Replay the source's preliminary four-chamber steps as a controlled case."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys

from run_svzerod_four_chamber import CASE_SHA, MODULE_SHA, digest, read_csv
from audit_svzerod_four_chamber_fields import CHAMBER_PRESSURES, VALVE_FIELDS, chamber_pressure, valve_residual


def first_values(path):
    result = {}
    with path.open(newline='') as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != ['name', 'time', 'y']:
            raise ValueError('unexpected reference header')
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError('malformed reference row')
            t = float(row['time'])
            if t == 0.:
                value = float(row['y'])
                if row['name'] in result or not math.isfinite(value):
                    raise ValueError('duplicate or nonfinite initial value')
                result[row['name']] = value
    if len(result) != 48:
        raise ValueError('reference initial field count')
    return result


def compare_initial(actual, reference):
    if len(reference) != 48 or set(actual) != set(reference):
        raise ValueError('field mismatch')
    if any(not math.isfinite(v) for v in list(actual.values()) + list(reference.values())):
        raise ValueError('nonfinite field')
    return {k: {'replay': actual[k], 'published_initial': reference[k],
                'normalized_difference': abs(actual[k]-reference[k])/(1.+abs(reference[k]))}
            for k in sorted(reference)}


def equations(case, state, time):
    chambers = {c['name']: c for c in case['chambers']}
    valves = {v['name']: v for v in case['valves']}
    if set(chambers) != set(CHAMBER_PRESSURES) or set(valves) != set(VALVE_FIELDS):
        raise ValueError('unexpected model')
    result = {}
    for name, pressure in CHAMBER_PRESSURES.items():
        p = state[pressure]
        expected = chamber_pressure(time, case['simulation_parameters']['cardiac_period'],
                                    chambers[name], state['Vc:'+name])
        scale = max(1., abs(p), abs(expected))
        result['chamber:'+name] = {'residual': p-expected, 'pressure_scale': scale,
                                   'normalized_residual': abs(p-expected)/scale}
    for name, (up, down, flow) in VALVE_FIELDS.items():
        residual = valve_residual(state[up], state[down], state[flow], valves[name])
        scale = max(1., abs(state[up]), abs(state[down]))
        result['valve:'+name] = {'residual': residual, 'pressure_scale': scale,
                                 'normalized_residual': abs(residual)/scale}
    if any(not math.isfinite(x) for v in result.values() for x in v.values()):
        raise ValueError('nonfinite residual')
    return result


def interpolate(a, b, alpha):
    if set(a) != set(b) or not 0. <= alpha <= 1.:
        raise ValueError('incompatible stage')
    return {k: a[k] + alpha*(b[k]-a[k]) for k in a}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path); p.add_argument('module', type=Path)
    p.add_argument('thirty_cycle_directory', type=Path); p.add_argument('new_output_directory', type=Path)
    args = p.parse_args()
    root = Path(__file__).resolve().parent.parent
    casepath = args.source/'tests/cases/piecewise_Chamber_and_Valve.json'
    refpath = args.thirty_cycle_directory/'external-full.csv'
    priorpath = root/'docs/evidence/svzerod-four-chamber-30-cycle.json'
    prior = json.loads(priorpath.read_text())
    if digest(casepath) != CASE_SHA or digest(args.module) != MODULE_SHA or prior['status'] != 'failed':
        raise SystemExit('source or receipt identity mismatch')
    if digest(refpath) != prior['artifact_sha256']['external-full.csv']:
        raise SystemExit('published trajectory mismatch')
    case = json.loads(casepath.read_text()); config = json.loads(json.dumps(case))
    settings = config['simulation_parameters']
    if settings.get('steady_initial', True) is not True or settings.get('rho_infty', .5) != .5:
        raise SystemExit('unexpected initializer configuration')
    settings.update({'steady_initial': False, 'number_of_cardiac_cycles': 4,
                     'number_of_time_pts_per_cardiac_cycle': 11, 'output_all_cycles': True})
    reference = first_values(refpath)
    out = args.new_output_directory.resolve(); out.mkdir()
    inp = out/'replay-case.json'; csvpath = out/'replay.csv'
    inp.write_text(json.dumps(config, indent=2)+'\n')
    env = dict(os.environ, PYTHONPATH=str(args.module.resolve().parent))
    with (out/'replay.log').open('w') as log:
        subprocess.run([sys.executable, '-c', 'import svzerod; svzerod.run_simulation_cli()',
                        str(inp), str(csvpath)], env=env, stdout=log, stderr=subprocess.STDOUT,
                       check=True, timeout=180)
    groups, _ = read_csv(csvpath, 41); period = settings['cardiac_period']
    if any(abs(t-i*period/10)>1e-9 for values in groups.values() for i,(t,_) in enumerate(values)):
        raise ValueError('unexpected replay grid')
    previous = {k:v[30][1] for k,v in groups.items()}
    final = {k:v[31][1] for k,v in groups.items()}
    stage = interpolate(previous, final, 2/3)
    comparisons = compare_initial(final, reference)
    stage_time = (30.+2/3)*period/10
    stage_equations = equations(case, stage, stage_time)
    result = {'schema':'heart-svzerod-four-chamber-initializer-replay-v1',
              'scope':'source-informed external initializer replay; not independent or clinical validation',
              'case_sha256':CASE_SHA, 'module_sha256':MODULE_SHA,
              'published_trajectory_sha256':digest(refpath), 'prior_receipt_sha256':digest(priorpath),
              'script_sha256':digest(Path(__file__)), 'replay_step':31, 'alpha_f':2/3,
              'stage_time':stage_time, 'endpoint_time':31*period/10,
              'fields':comparisons, 'stage_equations':stage_equations,
              'endpoint_equations_at_replay_time':equations(case,final,31*period/10),
              'endpoint_equations_at_reset_time':equations(case,final,0.)}
    result['checks'] = {
        'reported_initial_fields_match':max(v['normalized_difference'] for v in comparisons.values()) < 1e-8,
        'last_preliminary_stage_equations':max(v['normalized_residual'] for v in stage_equations.values()) < 1e-8}
    result['artifact_sha256'] = {x.name:digest(x) for x in sorted(out.iterdir()) if x.is_file()}
    with (out/'audit.json').open('x') as f:
        json.dump(result,f,indent=2,sort_keys=True,allow_nan=False); f.write('\n')
    print(json.dumps(result['checks'],sort_keys=True))
    if not all(result['checks'].values()):
        raise SystemExit('initializer replay failed; see audit')


if __name__ == '__main__':
    main()
