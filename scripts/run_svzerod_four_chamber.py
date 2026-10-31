#!/usr/bin/env python3
"""Run a pinned published four-chamber case and its finer-step control.

External research baseline only; no Heart cross-solver or clinical claim.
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

CASE_SHA = '4a22fb645ea503e18950f14e30004ac135386e365ec299c96134db99ca9ce2b8'
REFERENCE_SHA = '0fd4a1d74c57794877f5f24b984d002e488908a3daaf7a9c134981d80b8eb6ad'
MODULE_SHA = 'd95df5599ad50a3862a8b344524c006506b9eb5558d4f47814895cc305310eae'
VALVES = [('flow:right_atrium:tricuspid', 'flow:tricuspid:right_ventricle'),
          ('flow:right_ventricle:pulmonary', 'flow:pulmonary:pul_artery'),
          ('flow:left_atrium:mitral', 'flow:mitral:left_ventricle'),
          ('flow:left_ventricle:aortic', 'flow:aortic:sys_artery')]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path, samples):
    if path.stat().st_size > 32 * 1024 * 1024:
        raise ValueError('output size limit')
    groups = collections.defaultdict(list)
    ordered = []
    with path.open(newline='') as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != ['name', 'time', 'y']:
            raise ValueError(f'unexpected output header: {reader.fieldnames}')
        for row in reader:
            if len(ordered) >= 48 * samples or None in row or any(v is None for v in row.values()):
                raise ValueError('malformed or oversized output')
            t, y = float(row['time']), float(row['y'])
            if not math.isfinite(t) or not math.isfinite(y):
                raise ValueError('nonfinite output')
            groups[row['name']].append((t, y))
            ordered.append((row['name'], t, y))
    if len(groups) != 48 or len(ordered) != 48 * samples or any(len(v) != samples for v in groups.values()):
        raise ValueError('unexpected output shape')
    for values in groups.values():
        if any(a[0] >= b[0] for a, b in zip(values, values[1:])):
            raise ValueError('unordered variable times')
    return groups, ordered


def evaluate(coarse, fine, ordered, reference):
    if set(coarse) != set(fine):
        raise ValueError('variable sets differ')
    names, times, values = (reference[k] for k in ('name', 'time', 'y'))
    if any(len(x) != len(ordered) for x in (names, times, values)):
        raise ValueError('published reference shape mismatch')
    max_scaled, max_time, failures = 0., 0., 0
    for i, (name, time, value) in enumerate(ordered):
        key = str(i)
        expected, expected_time = float(values[key]), float(times[key])
        if names[key] != name or not all(map(math.isfinite, (expected, expected_time))):
            raise ValueError('published reference order or value mismatch')
        error = abs(value - expected) / (1. + abs(expected))
        max_scaled = max(max_scaled, error)
        max_time = max(max_time, abs(time - expected_time))
        failures += error > 1e-7
    time_difference = 0.
    fields = {}
    for name in sorted(coarse):
        c, f = coarse[name], fine[name]
        expected_times = [t for (a, b) in zip(c, c[1:]) for t in (a[0], (a[0] + b[0]) / 2)] + [c[-1][0]]
        if len(expected_times) != len(f):
            raise ValueError('refinement time-grid size mismatch')
        time_difference = max(time_difference, max(abs(t - b[0]) for t, b in zip(expected_times, f)))
        scale = max(1., *(abs(x[1]) for x in c), *(abs(x[1]) for x in f))
        fields[name] = {'time_refinement_scaled_max': max(abs(a[1] - b[1]) / scale for a, b in zip(c, f[::2])),
                        'fine_cycle_endpoint_scaled_difference': abs(f[-1][1] - f[0][1]) / scale,
                        'scale': scale}
    flow_checks = {}
    for a, b in VALVES:
        x, y = fine[a], fine[b]
        delta_time = max(abs(u[0] - v[0]) for u, v in zip(x, y))
        scale = max(1., *(abs(v[1]) for v in x), *(abs(v[1]) for v in y))
        difference = max(abs(u[1] - v[1]) for u, v in zip(x, y))
        flow_checks[a] = {'other_endpoint': b, 'maximum_absolute_difference': difference,
                          'scale': scale, 'maximum_time_difference': delta_time,
                          'passed': difference <= 1e-6 * (1. + scale) and delta_time <= 1e-9}
    checks = {'published_reference_names_times_and_values': failures == 0 and max_time <= 1e-9,
              'matching_refinement_times': time_difference <= 1e-9,
              'all_time_refinement_scaled_differences_le_0_02': all(v['time_refinement_scaled_max'] <= .02 for v in fields.values()),
              'all_final_cycle_endpoint_scaled_differences_le_0_02': all(v['fine_cycle_endpoint_scaled_difference'] <= .02 for v in fields.values()),
              'valve_flow_continuity': all(v['passed'] for v in flow_checks.values())}
    return {'checks': checks, 'published_reference_max_normalized_error': max_scaled,
            'published_reference_failed_values': failures, 'published_reference_max_time_error': max_time,
            'refinement_max_time_error': time_difference, 'fields': fields, 'valves': flow_checks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('module', type=Path)
    parser.add_argument('new_output_directory', type=Path)
    args = parser.parse_args()
    case_path = args.source / 'tests/cases/piecewise_Chamber_and_Valve.json'
    ref_path = args.source / 'tests/cases/results/result_piecewise_Chamber_and_Valve.json'
    for path, expected in ((case_path, CASE_SHA), (ref_path, REFERENCE_SHA), (args.module, MODULE_SHA)):
        if digest(path) != expected:
            raise SystemExit(f'hash mismatch: {path}')
    case = json.loads(case_path.read_text())
    reference = json.loads(ref_path.read_text())
    out = args.new_output_directory.resolve()
    out.mkdir()
    environment = dict(os.environ, PYTHONPATH=str(args.module.resolve().parent))
    groups, orders = [], []
    for label, samples in [('published', 689), ('fine', 1377)]:
        config = json.loads(json.dumps(case))
        config['simulation_parameters']['number_of_time_pts_per_cardiac_cycle'] = samples
        config_path, result_path = out / f'{label}-case.json', out / f'{label}.csv'
        config_path.write_text(json.dumps(config, indent=2) + '\n')
        with (out / f'{label}.log').open('w') as log:
            subprocess.run([sys.executable, '-c', 'import svzerod; svzerod.run_simulation_cli()',
                            str(config_path), str(result_path)], env=environment,
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=180)
        group, order = read_csv(result_path, samples)
        groups.append(group); orders.append(order)
    result = evaluate(groups[0], groups[1], orders[0], reference)
    result.update({'schema': 'heart-svzerod-four-chamber-baseline-v1',
                   'status': 'passed' if all(result['checks'].values()) else 'failed',
                   'scope': 'external solver regression and two-step sensitivity only; no Heart comparison or clinical validation',
                   'source_commit': '62aecfece16302879257dc4b6a8a93ea19ebf19d',
                   'published_case_sha256': CASE_SHA, 'published_reference_sha256': REFERENCE_SHA,
                   'external_module_sha256': MODULE_SHA, 'script_sha256': digest(Path(__file__)),
                   'python_version': sys.version.split()[0],
                   'artifacts_sha256': {p.name: digest(p) for p in sorted(out.iterdir()) if p.is_file()}})
    (out / 'audit.json').write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + '\n')
    print(json.dumps({'status': result['status'], 'checks': result['checks'],
                      'audit': str(out / 'audit.json')}, sort_keys=True))
    if result['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
