#!/usr/bin/env python3
"""Exercise refinement arithmetic, input identity and failure reporting."""
import copy
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from audit_hyperelastic_time_refinement import FLOORS


def trace(steps):
    rows = []
    for i in range(steps):
        t = (i + 1) / steps
        row = {'time_s': t, 'dt_s': 1.0 / steps}
        row.update({field: [t + 1.0 / steps] for field in FLOORS})
        rows.append(row)
    return {'schema': 'hyperelastic-objective-active-synthetic-v1', 'steps': steps,
            'period_s': 1.0, 'model': 'same', 'observations': rows}


def main():
    auditor = Path(__file__).with_name('audit_hyperelastic_time_refinement.py')
    with tempfile.TemporaryDirectory(prefix='heart-finite-refinement-') as temp:
        root = Path(temp)
        for case in ('valid', 'metadata', 'time', 'nonfinite', 'incomplete', 'growing_difference'):
            samples = [trace(2), trace(4), trace(8)]
            if case == 'metadata':
                samples[2]['model'] = 'different'
            elif case == 'time':
                samples[2]['observations'][0]['time_s'] += 0.01
            elif case == 'nonfinite':
                samples[2]['observations'][1]['fluid_pressure'][0] = float('nan')
            elif case == 'incomplete':
                samples[2]['observations'].pop()
            elif case == 'growing_difference':
                samples[2]['observations'][-1]['fluid_pressure'][0] += 10.0
            paths = []
            for i, sample in enumerate(copy.deepcopy(samples)):
                path = root / f'{case}-{i}.json'
                path.write_text(json.dumps(sample))
                paths.append(str(path))
            output = root / f'{case}-report.json'
            result = subprocess.run([sys.executable, str(auditor), str(output), *paths],
                                    capture_output=True, text=True, check=False)
            if case == 'valid':
                assert result.returncode == 0 and json.loads(output.read_text())['passed'], result.stderr
            elif case == 'growing_difference':
                report = json.loads(output.read_text())
                assert result.returncode != 0 and not report['passed'] and not report['reduction_checks']['fluid_pressure']['passed']
            else:
                assert result.returncode != 0 and 'AssertionError' in result.stderr and not output.exists(), (case, result.stderr)
            print(case, 'accepted' if case == 'valid' else 'rejected')


if __name__ == '__main__':
    main()
