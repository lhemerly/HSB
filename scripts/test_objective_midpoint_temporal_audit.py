#!/usr/bin/env python3
"""Reject altered endpoint fields, thresholds and reported refinement gates."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 4:
        raise SystemExit('usage: test_objective_midpoint_temporal_audit.py TRACE PLAN OUTPUT')
    original = json.loads(Path(sys.argv[1]).read_text())
    assert original['completed']
    auditor = Path(__file__).with_name('audit_objective_midpoint_temporal.py')
    outcomes = {}
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        for name in ('field', 'difference', 'gate', 'limit', 'wall'):
            data = json.loads(json.dumps(original))
            if name == 'field':
                data['series'][1]['velocity'][0][0] += 0.01
            elif name == 'difference':
                data['pressure_adjacent_l2'][0] += 0.01
            elif name == 'gate':
                data['gates'][0] = not data['gates'][0]
            elif name == 'limit':
                data['ratio_limit'] = 0.99
            else:
                data['series'][0]['max_wall'] = 0.01
            trace = root / 'trace.json'
            trace.write_text(json.dumps(data))
            run = subprocess.run([sys.executable, str(auditor), str(trace), sys.argv[2], str(root / 'out.json')],
                                 capture_output=True, text=True, check=False)
            outcomes[name] = {'rejected': run.returncode != 0, 'assertion': 'AssertionError' in run.stderr}
            if not all(outcomes[name].values()):
                raise RuntimeError(f'audit failed to reject {name}: {run.stderr}')
    Path(sys.argv[3]).write_text(json.dumps(outcomes, indent=2, sort_keys=True) + '\n')
    print('five corrupted temporal traces rejected')


if __name__ == '__main__':
    main()
