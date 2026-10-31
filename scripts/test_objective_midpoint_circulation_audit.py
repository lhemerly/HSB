#!/usr/bin/env python3
"""Check that the circulation component audit rejects corrupted ledgers."""
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: test_objective_midpoint_circulation_audit.py FIXTURE_DIR OUTPUT_JSON')
    source = Path(sys.argv[1])
    auditor = Path(__file__).with_name('audit_objective_circulation.py')
    mutations = ['pressure', 'port_volume', 'source', 'sweep', 'total_volume']
    result = {}
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        for name in mutations:
            dest = root / name
            shutil.copytree(source, dest)
            trace = json.loads((dest / 'trace.json').read_text())
            row = trace['next']
            if name == 'pressure':
                row['pressure_pa'][0] += 0.1
            elif name == 'port_volume':
                row['port_volume_m3'][0] += 1e-12
            elif name == 'source':
                row['source_start_m3_s'][0] += 1e-6
            elif name == 'sweep':
                face = trace['groups'][0][0]
                row['exchanges'][face]['swept_mesh_volume_m3'] += 1e-12
            else:
                row['total_change_m3'] += 1e-12
            (dest / 'trace.json').write_text(json.dumps(trace))
            run = subprocess.run([sys.executable, str(auditor), str(dest), str(root / 'out.json')],
                                 capture_output=True, text=True, check=False)
            result[name] = {'rejected': run.returncode != 0, 'assertion': 'AssertionError' in run.stderr}
            if not result[name]['rejected'] or not result[name]['assertion']:
                raise RuntimeError(f'audit failed to reject {name}: {run.stderr}')
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print('five corrupted circulation ledgers rejected')


if __name__ == '__main__':
    main()
