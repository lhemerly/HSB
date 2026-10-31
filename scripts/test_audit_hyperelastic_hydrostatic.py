#!/usr/bin/env python3
"""Check that the hydrostatic solid auditor rejects altered fixture fields."""
import copy
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    if len(sys.argv) != 2:
        raise SystemExit('usage: test_audit_hyperelastic_hydrostatic.py TRACE_JSON')
    trace = json.loads(Path(sys.argv[1]).read_text())
    fixed = {tuple(value) for value in trace['fixed_dofs']}
    vertex, axis = next((v, a) for v in range(len(trace['solid_points'])) for a in range(3) if (v, a) not in fixed)
    auditor = Path(__file__).with_name('audit_hyperelastic_hydrostatic.py')
    with tempfile.TemporaryDirectory(prefix='heart-hydrostatic-audit-guard-') as temporary:
        directory = Path(temporary)
        for mode in ('valid', 'force', 'mass', 'material', 'displacement'):
            data = copy.deepcopy(trace)
            if mode == 'force':
                data['force_n'][vertex][axis] += 1e-3
            elif mode == 'mass':
                data['mass_kg'][vertex] *= 1.01
            elif mode == 'material':
                data['young_pa'] = 1001.
            elif mode == 'displacement':
                data['displacement_m'][vertex][axis] += 0.01
            source = directory / (mode + '.json')
            report = directory / (mode + '-audit.json')
            source.write_text(json.dumps(data))
            result = subprocess.run([sys.executable, str(auditor), str(source), str(report)],
                                    env={**os.environ, 'OPENBLAS_NUM_THREADS': '1'},
                                    capture_output=True, text=True, check=False)
            if (result.returncode == 0 and report.exists()) != (mode == 'valid'):
                raise RuntimeError(mode + ': unexpected audit result: ' + result.stderr)
            print(mode + (' accepted' if mode == 'valid' else ' rejected'))


if __name__ == '__main__':
    main()
