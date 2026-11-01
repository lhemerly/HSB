#!/usr/bin/env python3
"""Check matched private cohort runs and summarize closure sensitivity."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics

from run_tunedal_cohort import HASHES, audit, cycle_repeatability


def distribution(values):
    return {'min': min(values), 'median': statistics.median(values), 'max': max(values)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('discontinuous', type=Path)
    parser.add_argument('closed', type=Path)
    args = parser.parse_args()
    original = json.loads((args.discontinuous / 'cohort.json').read_text())
    closed = json.loads((args.closed / 'cohort.json').read_text())
    if (original['inlet_endpoint_policy'] != 'acknowledged measured gap, samples unchanged'
            or closed['inlet_endpoint_policy'] != 'symmetric endpoint mean, interior samples unchanged'):
        raise ValueError('unexpected cohort policies')
    for cohort in (original, closed):
        if cohort['selected'] != 10 or cohort['completed_and_independently_checked'] != 10:
            raise ValueError('all ten specified cases must be complete')
        if [r['case'] for r in cohort['records']] != list(range(1, 11)):
            raise ValueError('case order or identity mismatch')
        if any(r['status'] != 'complete' for r in cohort['records']):
            raise ValueError('a recorded case is not complete')
    seam = {}
    for n in range(1, 11):
        a, b = args.discontinuous / f'P{n}', args.closed / f'P{n}'
        for name in ('valve.csv', 'ascending-aorta.csv'):
            if (a / 'inputs' / name).read_bytes() != (b / 'inputs' / name).read_bytes():
                raise ValueError('observation data differ between paired runs')
        def read_wave(path):
            with path.open(newline='') as stream:
                return [(float(row['time']), float(row['value'])) for row in csv.DictReader(stream)]
        raw, edited = read_wave(a / 'inputs/valve.csv'), read_wave(b / 'inputs/valve-closed.csv')
        if (len(raw) != 40 or len(edited) != 40
                or [x[0] for x in raw] != [x[0] for x in edited]
                or raw[1:-1] != edited[1:-1]
                or edited[0][1] != edited[-1][1]
                or edited[0][1] != 0.5 * raw[0][1] + 0.5 * raw[-1][1]):
            raise ValueError('unexpected waveform edit')
        def volume(points):
            return sum((points[i + 1][0] - points[i][0]) * (points[i][1] + points[i + 1][1]) / 2 for i in range(39))
        prep_a = json.loads((a / 'inputs/preparation.json').read_text())
        prep_b = json.loads((b / 'inputs/preparation.json').read_text())
        if (prep_a['source_sha256'] != HASHES[n - 1] or prep_a['source_sha256'] != prep_b['source_sha256'] or prep_a['period_s'] != prep_b['period_s']
                or prep_b['imposed_endpoint_gap_ml_per_s'] != 0
                or not math.isclose(prep_b['integrated_inlet_volume_change_ml'], volume(edited) - volume(raw), rel_tol=0, abs_tol=1e-12)):
            raise ValueError('preparation receipt mismatch')
        case_a = json.loads((a / 'inlet/case.json').read_text())
        case_b = json.loads((b / 'inlet/case.json').read_text())
        if (case_a['boundary_conditions'][0]['bc_values']['Q'] != [x[1] for x in raw]
                or case_b['boundary_conditions'][0]['bc_values']['Q'] != [x[1] for x in edited]):
            raise ValueError('imposed flow differs from recorded input')
        case_b['boundary_conditions'][0]['bc_values']['Q'] = [x[1] for x in raw]
        if case_a != case_b:
            raise ValueError('other solver case parameters differ')
        execution_a = json.loads((a / 'run/execution.json').read_text())
        execution_b = json.loads((b / 'run/execution.json').read_text())
        if execution_a['solver_sha256'] != execution_b['solver_sha256']:
            raise ValueError('solver executables differ')
        for root, prep, execution, record in ((a, prep_a, execution_a, original['records'][n - 1]), (b, prep_b, execution_b, closed['records'][n - 1])):
            if (record['inlet_endpoint_gap'] != abs(prep['endpoint_difference_ml_per_s'])
                    or record['inlet_volume_change'] != prep['integrated_inlet_volume_change_ml']):
                raise ValueError('cohort inlet summary differs from receipt')
            digest = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
            if (execution['status'] != 'passed' or digest(root / 'run/output.csv') != execution['result']['csv_sha256']
                    or digest(root / 'run/case.json') != execution['case_sha256']
                    or digest(root / 'inlet/case.json') != execution['source_sha256']):
                raise ValueError('solver run integrity mismatch')
            for field, observation, name in [('flow:branch0_seg0:OUT', 'ascending-aorta.csv', 'downstream'), ('flow:INFLOW:branch0_seg0', 'valve.csv', 'inlet-check')]:
                result = audit(root, field, observation, name, prep['comparison_time_offset_s'])
                stored = record['downstream' if name == 'downstream' else 'inlet']
                if result != stored:
                    raise ValueError('cohort score differs from audited results')
            if cycle_repeatability(root, prep['period_s']) != record['cycle_max_differences']:
                raise ValueError('cohort repeatability differs from solver output')
        samples = json.loads((a / 'inlet-check/comparison.json').read_text())['result']['pairs']
        def side(predicted):
            if abs(predicted - raw[0][1]) < 1e-8:
                return 'first'
            if abs(predicted - raw[-1][1]) < 1e-8:
                return 'last'
            return 'other'
        tag = side(samples[0]['prediction']) + '->' + side(samples[-1]['prediction'])
        seam[tag] = seam.get(tag, 0) + 1
    a_records, b_records = original['records'], closed['records']
    def paired(field, key):
        return distribution([y[field][key] - x[field][key] for x, y in zip(a_records, b_records)])
    output = {'cases_audited': 10, 'discontinuous_seam_at_9T_and_10T': seam,
              'closed_minus_discontinuous_downstream_rmse_ml_per_s': paired('downstream', 'rmse'),
              'closed_minus_discontinuous_cycle_flow_max_ml_per_s': paired('cycle_max_differences', 'flow:branch0_seg0:OUT'),
              'closed_minus_discontinuous_cycle_pressure_max_mmhg': paired('cycle_max_differences', 'pressure:branch0_seg0:OUT')}
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
