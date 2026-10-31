#!/usr/bin/env python3
"""Ensure the independent solid-patch auditor detects corrupted saved fields."""
import argparse
import copy
import json
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('solid_vtu', type=Path)
    parser.add_argument('boundary_tags', type=Path)
    parser.add_argument('fields', type=Path)
    parser.add_argument('solver_report', type=Path)
    args = parser.parse_args()
    original = json.loads(args.fields.read_text())
    for field in ('displacement_m', 'internal_force_n', 'reaction_force_n'):
        altered = copy.deepcopy(original)
        altered[field][0][0] += 0.1
        with tempfile.TemporaryDirectory(prefix='heart-solid-patch-mutation-') as tmp:
            fields = Path(tmp) / 'fields.json'
            fields.write_text(json.dumps(altered))
            result = subprocess.run(['python3', 'scripts/audit_svmultiphysics_solid_patch.py',
                str(args.solid_vtu), str(args.boundary_tags), str(fields), str(args.solver_report),
                str(Path(tmp) / 'audit.json')], capture_output=True, text=True, check=False)
            if result.returncode == 0 or 'independent patch audit failed' not in result.stderr:
                raise RuntimeError(field + ' mutation not rejected: ' + result.stderr)
        print(field, 'mutation rejected')


if __name__ == '__main__':
    main()
