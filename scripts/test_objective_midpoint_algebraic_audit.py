#!/usr/bin/env python3
"""Check algebraic sensitivity audit rejection of altered fields and limits."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 5:
        raise SystemExit('usage: test_objective_midpoint_algebraic_audit.py TRACE BASELINE PLAN OUTPUT')
    original = json.loads(Path(sys.argv[1]).read_text())
    assert original['completed']
    auditor = Path(__file__).with_name('audit_objective_midpoint_algebraic.py')
    outcomes = {}
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        for name in ('field', 'difference', 'gate', 'target', 'residual'):
            data = json.loads(json.dumps(original))
            if name == 'field':
                data['series'][1]['pressure'][0] += 0.01
            elif name == 'difference':
                data['differences'][1][0] += 0.01
            elif name == 'gate':
                data['gates'][1] = not data['gates'][1]
            elif name == 'target':
                data['linear_target'] = 1e-11
            else:
                data['series'][0]['max_algebraic_residual'] = 0.01
            trace = root / 'trace.json'
            trace.write_text(json.dumps(data))
            run = subprocess.run([sys.executable, str(auditor), str(trace), sys.argv[2], sys.argv[3], str(root / 'out.json')],
                                 capture_output=True, text=True, check=False)
            outcomes[name] = {'rejected': run.returncode != 0, 'assertion': 'AssertionError' in run.stderr}
            if not all(outcomes[name].values()):
                raise RuntimeError(f'audit failed to reject {name}: {run.stderr}')
    Path(sys.argv[4]).write_text(json.dumps(outcomes, indent=2, sort_keys=True)+'\n')
    print('five corrupted algebraic traces rejected')


if __name__ == '__main__':
    main()
