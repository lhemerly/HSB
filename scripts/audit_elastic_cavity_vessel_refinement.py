#!/usr/bin/env python3
"""Run and independently audit the predeclared vessel-grid experiment."""
import hashlib
import json
import math
from pathlib import Path
import resource
import subprocess
import time

DIRECTORY = Path('data/elastic-cavity-vessel-refinement-v1')
REPORT = Path('docs/evidence/elastic-cavity-vessel-refinement.json')
TRAJECTORY = DIRECTORY/'trajectory.json'
COMMAND = ['cargo', 'run', '--quiet', '--release', '--locked', '-p', 'hemo-coupling', '--features', 'elastic-cavity', '--example', 'elastic_cavity_vessel_refinement']
GRIDS = [16, 32, 64, 128]


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def audit(data):
    if (data['duration'], data['inner_step'], data['resistance'], data['tube_length'],
        data['unstressed_volume'], data['compliances'], data['young'], data['poisson']) != (
            .08, .000125, 5e6, .01, 1e-4, [3.5e-7, 7.5e-7], 1e6, .3):
        raise ValueError('fixture configuration mismatch')
    if len(data['runs']) != len(GRIDS):
        raise ValueError('run count mismatch')
    compliance = (1+data['poisson'])*(1-2*data['poisson'])/(data['young']*(1-data['poisson']))
    results = []
    for run, cells in zip(data['runs'], GRIDS, strict=True):
        step, count = .0025, 32
        if run['cell_count'] != cells or run['outer_step'] != step or run['expected_count'] != count:
            raise ValueError('run schedule mismatch')
        problems = []
        if run['failure'] is not None or len(run['records']) != count:
            problems.append({'failure': run['failure'], 'completed_steps': len(run['records'])})
        prev = run['initial']
        if (abs(prev['time']) > 1e-12 or abs(prev['network_time']) > 1e-12
            or abs(prev['cavity_pressure']-.1) > 1e-9
            or any(abs(a-b) > 1e-9 for a,b in zip(prev['compartment_pressures'],[.069,.531],strict=True))
            or any(abs(cell['area']-9e-6) > 1e-15 or abs(cell['flow']) > 1e-15 for cell in prev['cells'])):
            problems.append({'reason':'initial state differs from fixed plan'})
        initial_total = prev['combined_volume']
        max_volume = max_pressure = max_clock = max_flow = 0.0
        phases = []
        network_steps = network_attempts = pressure_evaluations = 0

        def snapshot(state):
            nonlocal max_volume, max_pressure, max_clock, max_flow
            if len(state['cells']) != cells or len(state['compartment_volumes']) != 2 or len(state['compartment_pressures']) != 2:
                raise ValueError('unexpected state shape')
            values = [state['time'], state['network_time'], state['cavity_volume'], state['cavity_pressure'],
                      state['vessel_volume'], state['circulation_volume'], state['combined_volume'],
                      *state['compartment_volumes'], *state['compartment_pressures'],
                      *(x for cell in state['cells'] for x in (cell['area'], cell['flow']))]
            if not all(math.isfinite(value) for value in values):
                raise ValueError('nonfinite state')
            vessel = sum(cell['area'] for cell in state['cells']) * data['tube_length'] / cells
            circulation = vessel + sum(state['compartment_volumes'])
            expected_pressure = [(volume-data['unstressed_volume'])/c for volume,c in
                                 zip(state['compartment_volumes'], data['compliances'], strict=True)]
            max_volume = max(max_volume, abs(state['vessel_volume']-vessel),
                abs(state['circulation_volume']-circulation),
                abs(state['combined_volume']-circulation-state['cavity_volume']),
                abs(state['combined_volume']-initial_total),
                abs(state['cavity_volume']-(1+compliance*state['cavity_pressure'])))
            max_pressure = max(max_pressure, *(abs(a-b) for a,b in
                zip(state['compartment_pressures'], expected_pressure, strict=True)))
            max_clock = max(max_clock, abs(state['time']-state['network_time']))
            max_flow = max(max_flow, *(abs(cell['flow']) for cell in state['cells']))

        snapshot(prev)
        for index, entry in enumerate(run['records'], 1):
            state, report = entry['state'], entry['report']
            if not all(math.isfinite(value) for value in report.values()):
                raise ValueError('nonfinite step report')
            snapshot(state)
            pressure = state['cavity_pressure']
            source_pressure = state['compartment_pressures'][1]
            q = (source_pressure-pressure)/data['resistance']
            dv = state['cavity_volume']-prev['cavity_volume']
            dc = state['circulation_volume']-prev['circulation_volume']
            max_clock = max(max_clock, abs(state['time']-step*index), abs(report['dt']-step))
            max_volume = max(max_volume, abs(report['inflow']-q)*step,
                abs(report['resistor_volume']-q*step), abs(report['cavity_volume_change']-dv),
                abs(report['volume_residual']-(dv-step*q)), abs(report['source_volume']+dv),
                abs(report['source_residual']-dc-dv),
                abs(report['combined_error']-(state['combined_volume']-prev['combined_volume'])),
                abs(report['volume_residual']), abs(report['network_balance']))
            max_pressure = max(max_pressure, abs(report['source_pressure']-source_pressure))
            if (report['pressure_evaluations'] < 2 or report['network_steps'] < report['pressure_evaluations']
                or report['network_attempts'] < report['network_steps']
                or any(not isinstance(report[name], int) for name in ('pressure_evaluations', 'network_steps', 'network_attempts'))):
                problems.append({'reason':'invalid pressure search or network work counts', 'step':index})
            pressure_evaluations += report['pressure_evaluations']
            network_steps += report['network_steps']
            network_attempts += report['network_attempts']
            if index % (count//4) == 0:
                phases.append({'time':state['time'], 'pressure_pa':[pressure,*state['compartment_pressures']],
                               'midpoint_flow_m3_s':(state['cells'][cells//2-1]['flow']+state['cells'][cells//2]['flow'])/2})
            prev = state
        if max_volume > 1e-12 or max_pressure > 1e-9 or max_clock > 1e-12 or max_flow <= 1e-12:
            problems.append({'reason':'ledger, clock, pressure, or nonzero-flow gate'})
        results.append({'cell_count':cells, 'outer_step_s':step, 'completed_steps':len(run['records']), 'phases':phases,
            'maximum_volume_error_m3':max_volume,'maximum_pressure_error_pa':max_pressure,
            'maximum_clock_error_s':max_clock,'maximum_cell_flow_m3_s':max_flow,
            'pressure_evaluations':pressure_evaluations,
            'network_steps_all_pressure_evaluations':network_steps,'network_attempts_all_pressure_evaluations':network_attempts,
            'problems':problems,'passed':not problems})
    differences = []
    for coarse, fine in zip(results, results[1:]):
        if len(coarse['phases']) != 4 or len(fine['phases']) != 4:
            continue
        p = max(abs(a-b)/.5 for c,f in zip(coarse['phases'],fine['phases'],strict=True)
                for a,b in zip(c['pressure_pa'],f['pressure_pa'],strict=True))
        flow = max(abs(c['midpoint_flow_m3_s']-f['midpoint_flow_m3_s'])/1e-7
                   for c,f in zip(coarse['phases'],fine['phases'],strict=True))
        differences.append({'coarse_cells':coarse['cell_count'], 'fine_cells':fine['cell_count'],
                            'normalized_pressure':p, 'normalized_midpoint_flow':flow})
    passing = len(differences) == 3 and all(r['passed'] for r in results)
    if passing:
        passing = (all(d['normalized_pressure'] < .05 and d['normalized_midpoint_flow'] < .05 for d in differences)
                   and differences[-1]['normalized_pressure'] < .8*differences[0]['normalized_pressure']
                   and differences[-1]['normalized_midpoint_flow'] < .8*differences[0]['normalized_midpoint_flow'])
    ratios = None
    if len(differences) == 3:
        ratios = {}
        for metric in ('normalized_pressure', 'normalized_midpoint_flow'):
            first = differences[0][metric]
            ratios[metric] = differences[-1][metric]/first if first else None
    return {'runs':results, 'successive_differences':differences,
            'final_over_first_difference':ratios, 'passed':passing}


def main():
    DIRECTORY.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    process = subprocess.run(COMMAND, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
    duration = time.monotonic()-start
    (DIRECTORY/'stderr.log').write_bytes(process.stderr)
    TRAJECTORY.write_bytes(process.stdout)
    cpu_lines = Path('/proc/cpuinfo').read_text().splitlines() if Path('/proc/cpuinfo').exists() else []
    cpu_model = next((line.split(':',1)[1].strip() for line in cpu_lines if line.startswith('model name')), None)
    report = {'schema':'hemo-elastic-cavity-vessel-refinement-v1','command':COMMAND,
        'exit_code':process.returncode,'trajectory':str(TRAJECTORY),'trajectory_sha256':sha(TRAJECTORY),
        'plan_sha256':sha('docs/elastic-cavity-vessel-refinement-plan.md'),
        'fixture_sha256':sha('crates/hemo-coupling/examples/elastic_cavity_vessel_refinement.rs'),
        'script_sha256':sha(__file__),'process_wall_s_including_cargo':duration,
        'child_max_rss_kib_including_cargo':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        'rustc':subprocess.check_output(['rustc','--version'],text=True).strip(),
        'system':subprocess.check_output(['uname','-srmo'],text=True).strip(),
        'cpu_model':cpu_model,
        'scope':'synthetic quasi-static cavity and 0D/1D network; same-solver differences are not independent accuracy'}
    try:
        if process.returncode != 0:
            raise ValueError('fixture failed; see stderr log')
        report.update(audit(json.loads(process.stdout)))
    except (ValueError, KeyError, TypeError, IndexError, json.JSONDecodeError) as err:
        report.update({'passed':False,'audit_error':str(err)})
    REPORT.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    return 0 if report['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
