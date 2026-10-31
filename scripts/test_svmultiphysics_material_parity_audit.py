#!/usr/bin/env python3
"""Reject corrupted inputs and outputs in the material parity audit."""
import argparse
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('result', type=Path)
    args = parser.parse_args()
    original = json.loads(args.result.read_text())
    auditor = Path(__file__).with_name('audit_svmultiphysics_material_parity.py')
    with tempfile.TemporaryDirectory(prefix='heart-material-audit-') as temporary:
        root = Path(temporary)
        for name in ('stress', 'tangent', 'deformation', 'metadata'):
            data = copy.deepcopy(original)
            if name == 'stress': data['cases'][4]['first_piola'][0][0] += 1000
            if name == 'tangent': data['cases'][3]['tangent_action'][0][0] += 1000
            if name == 'deformation': data['cases'][2]['deformation_gradient'][0][0] += 0.01
            if name == 'metadata': data['upstream_commit'] = 'wrong'
            path = root / (name + '.json')
            path.write_text(json.dumps(data))
            result = subprocess.run([sys.executable, str(auditor), str(path), str(root/(name+'-audit.json'))],
                                    capture_output=True, check=False)
            if result.returncode == 0:
                raise RuntimeError(name + ' mutation was accepted')
            print(name + ' mutation rejected')


if __name__ == '__main__':
    main()
