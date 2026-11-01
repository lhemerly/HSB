#!/usr/bin/env python3
"""Compare a prespecified Colebank mouse pilot with measured cycle averages."""
import argparse
import bisect
import csv
import hashlib
import json
import math
from pathlib import Path

PERIOD = 0.11
FIELDS = {'plv': 'pressure:left_ventricle:aortic', 'pao': 'pressure:aortic:aorta', 'vlv': 'Vc:left_ventricle'}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def interpolate(times, values, t):
    j = bisect.bisect_left(times, t)
    if j == 0:
        if abs(times[0] - t) > 1e-9:
            raise ValueError('time before simulation range')
        return values[0]
    if j == len(times):
        if abs(times[-1] - t) > 1e-9:
            raise ValueError('time after simulation range')
        return values[-1]
    a, b = times[j - 1], times[j]
    return values[j - 1] + (values[j] - values[j - 1]) * (t - a) / (b - a)


def compare(prepared, run, output):
    if output.exists():
        raise ValueError('result must not exist')
    prep = json.loads((prepared / 'preparation.json').read_text())
    execution = json.loads((run / 'execution.json').read_text())
    if prep['source_sha256'] != '4873911c6df07eb8613b91a9af9f8e0f7c84d6b12a803970f6f460cd46bdf124':
        raise ValueError('unexpected data source')
    if execution['case_sha256'] != sha(prepared / 'case.json') or execution['result']['csv_sha256'] != sha(run / 'output.csv') or execution['exit_code'] != 0:
        raise ValueError('run identity mismatch')
    streams = {v: ([], []) for v in FIELDS.values()}
    with (run / 'output.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            if row['name'] in streams:
                times, values = streams[row['name']]
                t, v = float(row['time']), float(row['y'])
                if not math.isfinite(t) or not math.isfinite(v) or (times and t <= times[-1]):
                    raise ValueError('invalid simulation series')
                times.append(t); values.append(v)
    result = {'status': 'computed', 'scope': 'single mouse, split consecutive processed cycles; descriptive only', 'source_mat_sha256': prep['source_sha256'], 'case_sha256': execution['case_sha256'], 'solver_sha256': execution['solver_sha256'], 'output_csv_sha256': execution['result']['csv_sha256'], 'phase_offset_samples': 2, 'phase_intervals_per_cycle': 49, 'metrics': {}}
    for key, field in FIELDS.items():
        times, values = streams[field]
        if len(times) != 12001 or abs(times[-1] - 30 * PERIOD) > 1e-8:
            raise ValueError('unexpected solver time grid')
        predicted = [interpolate(times, values, 29 * PERIOD + ((i + 2) % 49) * PERIOD / 49) for i in range(50)]
        previous = [interpolate(times, values, 28 * PERIOD + ((i + 2) % 49) * PERIOD / 49) for i in range(50)]
        entry = {'unit': 'µL' if key == 'vlv' else 'mmHg', 'maximum_previous_cycle_difference': max(abs(x-y) for x, y in zip(predicted, previous))}
        for role in ('training', 'holdout'):
            path = prepared / f'{role}-{key}.csv'
            with path.open(newline='') as f:
                rows = list(csv.DictReader(f))
            if len(rows) != 50 or any(abs(float(row['time']) - i * PERIOD / 49) > 1e-10 for i, row in enumerate(rows)):
                raise ValueError('unexpected observation time grid')
            measured = [float(row['value']) for row in rows]
            errors = [p - m for p, m in zip(predicted, measured)]
            entry[role] = {'observation_sha256': sha(path), 'rmse': math.sqrt(sum(e*e for e in errors) / len(errors)), 'bias': sum(errors) / len(errors)}
        result['metrics'][key] = entry
    output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('prepared', type=Path)
    parser.add_argument('run', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    compare(args.prepared, args.run, args.output)
