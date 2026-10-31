#!/usr/bin/env python3
"""Check that the finite-strain cycle audit rejects selected corruptions."""
import copy
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 2:
        raise SystemExit('usage: test_audit_hyperelastic_objective_active_cycle.py TRACE_JSON')
    original = json.loads(Path(sys.argv[1]).read_bytes())
    auditor = Path(__file__).with_name('audit_hyperelastic_objective_active_cycle.py')
    with tempfile.TemporaryDirectory(prefix='heart-finite-cycle-guards-') as directory:
        root = Path(directory)
        for case in ('valid', 'force', 'displacement', 'velocity', 'port', 'pressure', 'volume'):
            data = copy.deepcopy(original)
            row = data['observations'][0]
            if case == 'force':
                row['solid_force'][1][0] += 1e-4
            elif case == 'displacement':
                row['solid_displacement'][1][0] += 1e-5
            elif case == 'velocity':
                row['fluid_velocity'][0][0] += 1e-3
            elif case == 'port':
                row['port_volumes_m3'][0] += 1e-12
            elif case == 'pressure':
                row['compartment_pressures_pa'][0] += 1.0
            elif case == 'volume':
                row['circulation_volume_m3'] += 1e-12
            path = root / f'{case}.json'
            path.write_text(json.dumps(data))
            result = subprocess.run(
                [sys.executable, str(auditor), str(path), str(root / f'{case}-audit.json')],
                capture_output=True, text=True, check=False,
            )
            if case == 'valid':
                assert result.returncode == 0, result.stderr
            else:
                assert result.returncode != 0 and 'AssertionError' in result.stderr, (case, result.stderr)
            print(f'{case}: {"accepted" if case == "valid" else "rejected"}', flush=True)


if __name__ == '__main__':
    main()
