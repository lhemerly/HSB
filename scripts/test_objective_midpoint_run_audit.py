#!/usr/bin/env python3
"""Check that the midpoint run auditor rejects altered accounting."""
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: test_objective_midpoint_run_audit.py FIXTURE_DIR OUTPUT_JSON')
    source = Path(sys.argv[1])
    auditor = Path(__file__).with_name('audit_objective_midpoint_run.py')
    result = {}
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        for name in ('steps', 'admitted', 'reserved', 'cumulative', 'retry'):
            dest = root / name
            shutil.copytree(source, dest)
            trace = json.loads((dest / 'trace.json').read_text())
            if name == 'steps':
                for field in ('direct_steps', 'resumed_steps'):
                    trace[field][0]['fsi_evaluations'] += 1
            elif name == 'admitted':
                trace['direct_mortar']['admitted_work'] += 1
            elif name == 'reserved':
                trace['resumed_mortar']['retry_reserved_work'] += 1
            elif name == 'cumulative':
                for field in ('direct_steps', 'resumed_steps'):
                    trace[field][1]['cumulative_volume_change_m3'] += 1e-12
            else:
                trace['retry_usage']['fsi_evaluations'] += 1
            (dest / 'trace.json').write_text(json.dumps(trace))
            run = subprocess.run([sys.executable, str(auditor), str(dest), str(root / 'out.json')],
                                 capture_output=True, text=True, check=False)
            result[name] = {'rejected': run.returncode != 0, 'assertion': 'AssertionError' in run.stderr}
            if not result[name]['rejected'] or not result[name]['assertion']:
                raise RuntimeError(f'audit failed to reject {name}: {run.stderr}')
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print('five corrupted midpoint run ledgers rejected')


if __name__ == '__main__':
    main()
