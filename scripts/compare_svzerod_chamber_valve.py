#!/usr/bin/env python3
"""Compare synthetic closed chamber-valve solvers with a reduced RK4 reference."""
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

FIXTURE_SHA = 'e7193b675f9d7ae490d7bffc98e89d2bf1d8b382fa86e1cd030b01bab1a14d1e'
MODULE_SHA = 'd95df5599ad50a3862a8b344524c006506b9eb5558d4f47814895cc305310eae'
FIELDS = ('volume_a', 'volume_b', 'pressure_a', 'pressure_b', 'flow_ab', 'flow_ba')
EXTERNAL_NAMES = {'volume_a': 'Vc:A', 'volume_b': 'Vc:B', 'pressure_a': 'pressure:A:AB',
                  'pressure_b': 'pressure:B:BA', 'flow_ab': 'flow:A:AB', 'flow_ba': 'flow:B:BA'}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def values(t, a):
    phase = t % 1.0
    activation = math.sin(math.pi * phase / 0.4) ** 2 if phase < 0.4 else 0.0
    b = 2.2 - a
    pa, pb = (1.0 + 3.0 * activation) * (a - 0.5), 2.0 * (b - 0.5)
    delta = pa - pb
    ab = delta / (0.5 if delta >= 0 else 5.0)
    ba = -delta / (1.0 if delta <= 0 else 10.0)
    return (a, b, pa, pb, ab, ba)


def reference(substeps):
    """Solve the independent reduced one-state equation with fixed-step RK4."""
    if substeps % 3200:
        raise ValueError('reference must resolve the output grid')
    h, a = 1.0 / substeps, 1.2
    samples = []
    stride = substeps // 3200
    def rhs(t, volume):
        result = values(t, volume)
        return result[5] - result[4]
    for i in range(3 * substeps + 1):
        t = i * h
        if i % stride == 0:
            samples.append(values(t, a))
        if i == 3 * substeps:
            break
        k1 = rhs(t, a)
        k2 = rhs(t + h / 2, a + h * k1 / 2)
        k3 = rhs(t + h / 2, a + h * k2 / 2)
        k4 = rhs(t + h, a + h * k3)
        a += h * (k1 + 2*k2 + 2*k3 + k4) / 6
    return samples


def max_errors(actual, expected):
    if len(actual) != len(expected) or not actual:
        raise ValueError('sample count differs')
    if not all(math.isfinite(v) for rows in (actual, expected) for row in rows for v in row):
        raise ValueError('nonfinite solver result')
    return {name: max(abs(a[i] - b[i]) for a, b in zip(actual, expected))
            for i, name in enumerate(FIELDS)}


def read_external(path, intervals):
    variables = collections.defaultdict(list)
    with path.open(newline='') as stream:
        for row in csv.DictReader(stream):
            variables[row['name']].append((float(row['time']), float(row['y'])))
    names = list(EXTERNAL_NAMES.values()) + ['flow:AB:B', 'flow:BA:A']
    if any(name not in variables or len(variables[name]) != 3 * intervals + 1 for name in names):
        raise ValueError('missing external variables or sample count')
    for name in names:
        if any(not math.isfinite(t) or abs(t - i / intervals) > 1e-12 or not math.isfinite(y)
               for i, (t, y) in enumerate(variables[name])):
            raise ValueError('invalid external time or value')
    rows = [tuple(variables[EXTERNAL_NAMES[field]][i][1] for field in FIELDS)
            for i in range(3 * intervals + 1)]
    duplicate_flow_error = max(
        max(abs(a[1] - b[1]) for a, b in zip(variables[inlet], variables[outlet]))
        for inlet, outlet in (('flow:A:AB', 'flow:AB:B'), ('flow:B:BA', 'flow:BA:A')))
    return rows, duplicate_flow_error


def read_heart(raw, intervals):
    rows = list(csv.DictReader(raw.splitlines()))
    if len(rows) != 3 * intervals + 1:
        raise ValueError('incorrect Heart sample count')
    for i, row in enumerate(rows):
        t = float(row['time'])
        if not math.isfinite(t) or abs(t - i / intervals) > 1e-12:
            raise ValueError('incorrect Heart sample time')
    return [tuple(float(row[name]) for name in FIELDS) for row in rows]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('module', type=Path)
    parser.add_argument('heart', type=Path)
    parser.add_argument('new_output', type=Path)
    args = parser.parse_args()
    if args.new_output.exists():
        raise SystemExit('refusing to overwrite output')
    root = Path(__file__).resolve().parent.parent
    fixture = root / 'crates/hemo-solver-0d/tests/fixtures/svzerod-two-chamber.json'
    if digest(fixture) != FIXTURE_SHA or digest(args.module) != MODULE_SHA:
        raise SystemExit('fixture or external solver module hash mismatch')
    base = json.loads(fixture.read_text())
    coarse, fine = reference(64_000), reference(128_000)
    reference_difference = max_errors(coarse, fine)
    result = {'schema': 'heart-svzerod-chamber-valve-v1',
              'scope': 'custom synthetic closed circuit, not anatomical or clinical validation',
              'fixture_sha256': FIXTURE_SHA, 'external_module_sha256': MODULE_SHA,
              'heart_binary_sha256': digest(args.heart),
              'heart_example_sha256': digest(root / 'crates/hemo-solver-0d/examples/svzerod_chamber_valve.rs'),
              'comparison_script_sha256': digest(Path(__file__)),
              'reference_substeps_per_cycle': [64_000, 128_000],
              'reference_refinement_max_errors': reference_difference, 'runs': []}
    env = dict(os.environ, PYTHONPATH=str(args.module.resolve().parent))
    with tempfile.TemporaryDirectory(prefix='heart-svzerod-chamber-') as temporary:
        directory = Path(temporary)
        for intervals in (400, 800, 1600, 3200):
            config = json.loads(json.dumps(base))
            config['simulation_parameters']['number_of_time_pts_per_cardiac_cycle'] = intervals + 1
            input_path, output_path = directory / 'case.json', directory / 'external.csv'
            input_path.write_text(json.dumps(config))
            subprocess.run(['python3', '-c', 'import svzerod; svzerod.run_simulation_cli()',
                            str(input_path), str(output_path)], env=env, check=True)
            external, duplicate = read_external(output_path, intervals)
            process = subprocess.run([str(args.heart.resolve()), str(intervals)],
                                     capture_output=True, text=True, check=True)
            heart = read_heart(process.stdout, intervals)
            expected = fine[::3200 // intervals]
            record = {'intervals_per_cycle': intervals, 'samples': len(heart),
                      'heart_vs_reference_max_errors': max_errors(heart, expected),
                      'external_vs_reference_max_errors': max_errors(external, expected),
                      'heart_vs_external_max_errors': max_errors(heart, external),
                      'external_valve_in_out_max_error': duplicate,
                      'heart_total_volume_max_error': max(abs(row[0] + row[1] - 2.2) for row in heart),
                      'external_total_volume_max_error': max(abs(row[0] + row[1] - 2.2) for row in external),
                      'heart_flow_ab_range': [min(row[4] for row in heart), max(row[4] for row in heart)],
                      'external_flow_ab_range': [min(row[4] for row in external), max(row[4] for row in external)]}
            result['runs'].append(record)
    runs = result['runs']
    result['predeclared_checks'] = {
        'reference_refinement': max(reference_difference.values()) < 1e-8,
        'heart_matches_reference': all(max(run['heart_vs_reference_max_errors'].values()) < 2e-7 for run in runs),
        'finest_external_matches_reference': max(runs[-1]['external_vs_reference_max_errors'].values()) < 1e-4,
        'valve_flow_reverses': all(run['heart_flow_ab_range'][0] < 0 < run['heart_flow_ab_range'][1]
                                   and run['external_flow_ab_range'][0] < 0 < run['external_flow_ab_range'][1]
                                   for run in runs),
        'volume_conserved': all(max(run['heart_total_volume_max_error'], run['external_total_volume_max_error']) < 1e-8 for run in runs),
        'external_valve_flow_continuity': all(run['external_valve_in_out_max_error'] < 1e-8 for run in runs)}
    with args.new_output.open('x') as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')
    if not all(result['predeclared_checks'].values()):
        raise SystemExit('comparison failed predeclared checks; see output')


if __name__ == '__main__':
    main()
