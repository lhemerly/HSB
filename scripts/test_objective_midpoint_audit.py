#!/usr/bin/env python3
"""Check that the independent midpoint audit rejects corrupted histories and balances."""
import copy
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: test_objective_midpoint_audit.py TRACE_JSON OUTPUT_JSON')
    data = json.loads(Path(sys.argv[1]).read_text())
    auditor = Path(__file__).with_name('audit_objective_midpoint.py')
    changes = [('stage_f', 0, 0), ('endpoint_f', 0, 1), ('next_endpoint_f', 0, 2),
               ('solid_forces', 0, 0), ('moment', 0, None)]
    result = {}
    with tempfile.TemporaryDirectory() as temporary:
        directory = Path(temporary)
        for name, i, k in changes:
            corrupt = copy.deepcopy(data)
            if k is None:
                corrupt[name][i] += 0.01
            else:
                corrupt[name][i][k] += 0.01
            trace = directory / 'trace.json'
            trace.write_text(json.dumps(corrupt))
            run = subprocess.run([sys.executable, str(auditor), str(trace), str(directory / 'out.json')],
                                 capture_output=True, text=True, check=False)
            result[name] = {'rejected': run.returncode != 0, 'assertion': 'AssertionError' in run.stderr}
            if not result[name]['rejected'] or not result[name]['assertion']:
                raise RuntimeError(f'audit failed to reject corruption of {name}: {run.stderr}')
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print('five corrupted midpoint traces rejected')


if __name__ == '__main__':
    main()
