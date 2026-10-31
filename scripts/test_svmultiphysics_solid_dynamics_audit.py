#!/usr/bin/env python3
"""Check the independent dynamics auditor rejects corrupted saved fields."""
import argparse
import copy
import json
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('solid_vtu', type=Path)
    parser.add_argument('fields', type=Path)
    parser.add_argument('solver_report', type=Path)
    args = parser.parse_args()
    original = json.loads(args.fields.read_text())
    names = ('initial_velocity_m_s', 'displacement_m', 'velocity_m_s',
             'acceleration_m_s2', 'endpoint_force_n', 'lumped_mass_kg')
    for name in names:
        altered = copy.deepcopy(original)
        if name == 'lumped_mass_kg':
            altered[name][0] += 0.1
        else:
            altered[name][0][0] += 0.1
        with tempfile.TemporaryDirectory(prefix='heart-solid-dynamics-mutation-') as tmp:
            fields = Path(tmp) / 'fields.json'
            fields.write_text(json.dumps(altered))
            result = subprocess.run(['python3', 'scripts/audit_svmultiphysics_solid_dynamics.py',
                str(args.solid_vtu), str(fields), str(args.solver_report), str(Path(tmp) / 'audit.json')],
                capture_output=True, text=True, check=False)
            if result.returncode == 0 or 'independent solid dynamics audit failed' not in result.stderr:
                raise RuntimeError(name + ' mutation not rejected: ' + result.stderr)
        print(name, 'mutation rejected')


if __name__ == '__main__':
    main()
