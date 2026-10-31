#!/usr/bin/env python3
"""Check active-FSI solid audit against selected trace corruptions."""
import copy
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 2:
        raise SystemExit('usage: test_audit_active_fsi_solid.py TRACE_JSON')
    original = json.loads(Path(sys.argv[1]).read_bytes())
    auditor = Path(__file__).with_name('audit_active_fsi_solid.py')
    with tempfile.TemporaryDirectory(prefix='heart-active-fsi-audit-') as directory:
        root = Path(directory)
        for case in ('valid', 'force', 'displacement', 'tension', 'mass', 'work'):
            data = copy.deepcopy(original)
            state = data['states'][1]
            if case == 'force': state['active_force_n'][0][2] += 0.1
            elif case == 'displacement': state['displacement_m'][0][2] += 0.01
            elif case == 'tension': state['tension_pa'][0] += 1.0
            elif case == 'mass': data['lumped_mass_kg'][0] += 0.1
            elif case == 'work': state['active_work_j'] += 1e-18
            source = root / f'{case}.json'; source.write_text(json.dumps(data))
            result = subprocess.run([sys.executable,str(auditor),str(source),str(root/f'{case}-report.json')],
                                    capture_output=True,text=True,check=False)
            if case == 'valid': assert result.returncode == 0, result.stderr
            else: assert result.returncode != 0 and 'AssertionError' in result.stderr, (case,result.stderr)
            print(case, 'accepted' if case == 'valid' else 'rejected')


if __name__ == '__main__':
    main()
