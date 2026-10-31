#!/usr/bin/env python3
"""Ensure the midpoint FSI interface audit rejects corrupted evidence."""
import copy
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: test_objective_midpoint_fsi_audit.py TRACE_JSON OUTPUT_JSON')
    data = json.loads(Path(sys.argv[1]).read_text())
    auditor = Path(__file__).with_name('audit_objective_midpoint_fsi.py')
    fields = ['stage_f', 'fluid_forces', 'solid_stage_forces', 'endpoint_solid_force', 'endpoint_fluid_residual']
    result = {}
    with tempfile.TemporaryDirectory() as temporary:
        directory = Path(temporary)
        for field in fields:
            corrupted = copy.deepcopy(data)
            corrupted[field][0][0] += 0.01
            trace = directory / 'trace.json'
            trace.write_text(json.dumps(corrupted))
            run = subprocess.run([sys.executable, str(auditor), str(trace), str(directory / 'out.json')],
                                 capture_output=True, text=True, check=False)
            result[field] = {'rejected': run.returncode != 0, 'assertion': 'AssertionError' in run.stderr}
            if not result[field]['rejected'] or not result[field]['assertion']:
                raise RuntimeError(f'audit failed to reject corruption of {field}: {run.stderr}')
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print('five corrupted midpoint FSI traces rejected')


if __name__ == '__main__':
    main()
