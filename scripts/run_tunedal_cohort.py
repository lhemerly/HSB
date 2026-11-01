#!/usr/bin/env python3
"""Run a fixed, small public MRI-flow research cohort with private artifacts."""
import argparse
import bisect
from collections import Counter
import csv
import json
import math
import os
from pathlib import Path
import statistics
import subprocess
import sys

HASHES = [
    'f95a207bc2369a28319068fc825f134fce85b837688ce0acf452cc2d45462291',
    'db6e8534b5635b66f78d643ce5c4945841c78a68f01a326be4eb1aad2ac5b5be',
    '9836a689abbbac91c7cbebdd381de1afb68248822174e4466295b02e45d40b14',
    '20aff418f4f3f4c29f466a28c4c58863552ced20d7d448ba1d8db9dbd5017577',
    'cbde93f266726920f28d125ad072f79e441a971f82ca4fe26bc2af454bec319a',
    '0c5d5c48de360648c1fa6d4019dafafab24a235c6105555e6fead57c87ec50bb',
    '4d620ce254f5fca41740b4e9392e40158de250ed8fe93ed1b8d1e185d71e309a',
    '01bae4871597c094b8637e62bbaa5d48cbe69ffa04bdc1f28fa69dc2e83a802f',
    '067c8de4bc08f487fd7cc2fbccde476cc6ef8b95b75c8b5092eb4606ee0deb1a',
    '62c79c1059d5a6dc23ada2f45369fa1b17190036247439dfb526cecf852098f3',
]
SOURCE = 'https://github.com/kajtu/cardiovascularavatar_T2D_HT/blob/395ebf587849d7ee92d94a13ecfb1eaedea5622b/Data/inputdata_avatarmodel_P{}.mat'


def audit(root, field, obs_name, compare_name, offset):
    with (root / 'run' / 'output.csv').open(newline='') as stream:
        series = [(float(row['time']) + offset, float(row['y']))
                  for row in csv.DictReader(stream) if row['name'] == field]
    times = [p[0] for p in series]
    if len(times) < 2 or any(y <= x for x, y in zip(times, times[1:])):
        raise ValueError('invalid solver series')
    with (root / 'inputs' / obs_name).open(newline='') as stream:
        observations = [(float(row['time']), float(row['value'])) for row in csv.DictReader(stream)]
    report = json.loads((root / compare_name / 'comparison.json').read_text())['result']
    if len(observations) != 40 or len(report['pairs']) != 40:
        raise ValueError('unexpected observation count')
    residuals = []
    snaps = []
    for (t, observed), pair in zip(observations, report['pairs']):
        evaluation_time = max(times[0], min(times[-1], t))
        snap = abs(t - evaluation_time)
        if snap > 1e-12:
            raise ValueError('observation outside simulation')
        if evaluation_time != pair['evaluation_time']:
            raise ValueError('endpoint evaluation time mismatch')
        snaps.append(snap)
        i = bisect.bisect_left(times, evaluation_time)
        if i == 0:
            predicted = series[0][1]
        elif i == len(times):
            predicted = series[-1][1]
        else:
            a, b = series[i - 1:i + 1]
            predicted = a[1] + (b[1] - a[1]) * (evaluation_time - a[0]) / (b[0] - a[0])
        if not (math.isclose(predicted, pair['prediction'], rel_tol=1e-9, abs_tol=1e-8)
                and math.isclose(observed, pair['observed'], rel_tol=1e-12, abs_tol=1e-12)):
            raise ValueError('independent interpolation mismatch')
        residuals.append(predicted - observed)
    rmse = math.sqrt(sum(x * x for x in residuals) / len(residuals))
    bias = sum(residuals) / len(residuals)
    if not (math.isclose(rmse, report['root_mean_square_error'], rel_tol=1e-9, abs_tol=1e-8)
            and math.isclose(bias, report['bias'], rel_tol=1e-9, abs_tol=1e-8)
            and sum(x > 0 for x in snaps) == report['endpoint_snap_count']
            and max(snaps) == report['maximum_endpoint_snap']):
        raise ValueError('independent summary mismatch')
    interior_rmse = math.sqrt(sum(x * x for x in residuals[1:-1]) / (len(residuals) - 2))
    return {'rmse': rmse, 'interior_rmse': interior_rmse, 'bias': bias, 'first_residual': residuals[0], 'last_residual': residuals[-1], 'endpoint_snap_count': sum(x > 0 for x in snaps), 'max_endpoint_snap': max(snaps)}


def cycle_repeatability(root, period):
    fields = {'flow:branch0_seg0:OUT': [], 'pressure:branch0_seg0:OUT': []}
    with (root / 'run' / 'output.csv').open(newline='') as stream:
        for row in csv.DictReader(stream):
            if row['name'] in fields:
                fields[row['name']].append((float(row['time']), float(row['y'])))
    result = {}
    for field, samples in fields.items():
        if len(samples) != 8001 or any(not math.isfinite(t) or not math.isfinite(v) for t, v in samples):
            raise ValueError('unexpected cycle sample count or nonfinite value')
        for i, (t, _) in enumerate(samples):
            if not math.isclose(t, i * period / 800, rel_tol=1e-10, abs_tol=1e-10):
                raise ValueError('cycle sample times do not match the specified grid')
        result[field] = max(abs(samples[9 * 800 + i][1] - samples[8 * 800 + i][1]) for i in range(801))
    return result


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source-dir', required=True, type=Path, help='private directory containing P1.mat through P10.mat')
    p.add_argument('--solver', required=True, type=Path)
    p.add_argument('--hemo-sim', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path, help='new private directory')
    policy = p.add_mutually_exclusive_group()
    policy.add_argument('--acknowledge-discontinuous-inlet', action='store_true', help='research sensitivity study: preserve and allow each source waveform endpoint gap')
    policy.add_argument('--close-inlet-endpoints', action='store_true', help='research sensitivity study: replace both inlet endpoints by their mean')
    args = p.parse_args()
    source_dir, solver, hemo, out = (x.resolve() for x in (args.source_dir, args.solver, args.hemo_sim, args.output))
    prep = Path(__file__).resolve().with_name('prepare_tunedal_pilot.py')
    os.mkdir(out, 0o700)
    os.chmod(out, 0o700)
    records = []
    for n, digest in enumerate(HASHES, 1):
        root = out / f'P{n}'
        os.mkdir(root, 0o700)
        stage = 'prepare'
        def run(command):
            completed = subprocess.run(command, capture_output=True, text=True, timeout=60)
            (root / f'{stage}.log').write_text(completed.stdout + completed.stderr)
            if completed.returncode:
                raise RuntimeError(f'{stage} returned {completed.returncode}')
        try:
            prep_command = [sys.executable, str(prep), str(source_dir / f'P{n}.mat'), str(root / 'inputs'), '--source-sha256', digest, '--source-url', SOURCE.format(n)]
            if args.acknowledge_discontinuous_inlet:
                prep_command.append('--acknowledge-discontinuous-inlet')
            if args.close_inlet_endpoints:
                prep_command.append('--close-inlet-endpoints')
            run(prep_command)
            stage = 'inlet'
            preparation = json.loads((root / 'inputs/preparation.json').read_text())
            run([str(hemo), 'prepare-0d-inlet', '--case', str(root / 'inputs/case.json'), '--data', str(root / 'inputs' / preparation['imposed_waveform']), '--config', str(root / 'inputs/inlet-config.json'), '--output', str(root / 'inlet')])
            stage = 'solver'
            run([str(hemo), '--solver', str(solver), '--case', str(root / 'inlet/case.json'), '--output', str(root / 'run'), '--units', 'unverified', '--provenance', 'Published processed MRI flow; simplified research circuit'])
            offset = preparation['comparison_time_offset_s']
            for name, field, observation, role in [('downstream', 'flow:branch0_seg0:OUT', 'ascending-aorta.csv', 'unspecified'), ('inlet-check', 'flow:INFLOW:branch0_seg0', 'valve.csv', 'calibration')]:
                stage = name
                run([str(hemo), 'compare-data', '--run', str(root / 'run'), '--data', str(root / 'inputs' / observation), '--field', field, '--output', str(root / name), '--time-scale', '1', '--time-offset', str(offset), '--value-scale', '1', '--value-offset', '0', '--time-unit', 's', '--value-unit', 'mL/s', '--role', role, '--provenance', 'Published MRI-derived flow from same acquisition; research only', '--endpoint-time-tolerance', '1e-12'])
            stage = 'audit'
            downstream = audit(root, 'flow:branch0_seg0:OUT', 'ascending-aorta.csv', 'downstream', offset)
            inlet = audit(root, 'flow:INFLOW:branch0_seg0', 'valve.csv', 'inlet-check', offset)
            repeatability = cycle_repeatability(root, preparation['period_s'])
            records.append({'case': n, 'status': 'complete', 'inlet_endpoint_gap': abs(preparation['endpoint_difference_ml_per_s']), 'inlet_volume_change': preparation['integrated_inlet_volume_change_ml'], 'downstream': downstream, 'inlet': inlet, 'cycle_max_differences': repeatability})
        except (ValueError, OSError, RuntimeError, KeyError, subprocess.TimeoutExpired) as exc:
            records.append({'case': n, 'status': 'failed', 'stage': stage, 'error': str(exc)})
        print(f'Case {n}: {records[-1]["status"]}' + (f' at {stage}' if records[-1]['status'] != 'complete' else ''), flush=True)
    good = [x for x in records if x['status'] == 'complete']
    def distribution(values):
        return {'min': min(values), 'median': statistics.median(values), 'max': max(values)} if values else None
    summary = {'selected': len(records), 'completed_and_independently_checked': len(good),
               'inlet_endpoint_policy': 'symmetric endpoint mean, interior samples unchanged' if args.close_inlet_endpoints else ('acknowledged measured gap, samples unchanged' if args.acknowledge_discontinuous_inlet else 'fixed 15 mL/s pilot limit'),
               'failures_by_stage': dict(Counter(x['stage'] for x in records if x['status'] == 'failed')),
               'inlet_endpoint_gap': distribution([x['inlet_endpoint_gap'] for x in good]),
               'inlet_volume_change': distribution([x['inlet_volume_change'] for x in good]),
               'downstream_rmse': distribution([x['downstream']['rmse'] for x in good]),
               'downstream_interior_rmse': distribution([x['downstream']['interior_rmse'] for x in good]),
               'downstream_bias': distribution([x['downstream']['bias'] for x in good]),
               'inlet_rmse': distribution([x['inlet']['rmse'] for x in good]),
               'inlet_interior_rmse': distribution([x['inlet']['interior_rmse'] for x in good]),
               'absolute_final_inlet_residual': distribution([abs(x['inlet']['last_residual']) for x in good]),
               'cycle_flow_max_difference': distribution([x['cycle_max_differences']['flow:branch0_seg0:OUT'] for x in good]),
               'cycle_pressure_max_difference': distribution([x['cycle_max_differences']['pressure:branch0_seg0:OUT'] for x in good]),
               'records': records}
    (out / 'cohort.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n')
    print('Private cohort results:', out)
    if len(good) != len(records):
        sys.exit(1)


if __name__ == '__main__':
    main()
