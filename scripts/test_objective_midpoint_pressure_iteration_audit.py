#!/usr/bin/env python3
"""Check tolerance audit rejection of altered fields, bounds and gates."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 5:
        raise SystemExit('usage: test_objective_midpoint_pressure_iteration_audit.py TRACE BASELINE PLAN OUTPUT')
    original = json.loads(Path(sys.argv[1]).read_text())
    assert original['completed']
    auditor = Path(__file__).with_name('audit_objective_midpoint_pressure_iteration.py')
    outcomes = {}
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        for name in ('field', 'difference', 'gate', 'sensitivity', 'wall', 'pressure_iteration', 'iterations'):
            data = json.loads(json.dumps(original))
            if name == 'field':
                data['cases'][0]['series'][1]['velocity'][0][0] += 0.01
            elif name == 'difference':
                data['cases'][0]['differences'][1][0] += 0.01
            elif name == 'gate':
                data['cases'][1]['gates'][0] = not data['cases'][1]['gates'][0]
            elif name == 'sensitivity':
                data['sensitivity'][1] += 0.01
            elif name == 'wall':
                data['cases'][1]['series'][0]['max_wall'] = 0.01
            elif name == 'pressure_iteration':
                data['cases'][1]['series'][0]['max_pressure_iteration_change'] = 0.01
            else:
                data['cases'][0]['series'][0]['iterations'] = 1
            trace = root / 'trace.json'
            trace.write_text(json.dumps(data))
            run = subprocess.run([sys.executable, str(auditor), str(trace), sys.argv[2], sys.argv[3], str(root / 'out.json')],
                                 capture_output=True, text=True, check=False)
            outcomes[name] = {'rejected': run.returncode != 0, 'assertion': 'AssertionError' in run.stderr}
            if not all(outcomes[name].values()):
                raise RuntimeError(f'audit failed to reject {name}: {run.stderr}')
    Path(sys.argv[4]).write_text(json.dumps(outcomes, indent=2, sort_keys=True)+'\n')
    print('seven corrupted pressure iteration traces rejected')


if __name__ == '__main__':
    main()
