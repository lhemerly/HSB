#!/usr/bin/env python3
"""Check that the recorded-probe audit rejects corrupted fields and fluxes."""
import argparse
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('fluid', type=Path)
    parser.add_argument('tags', type=Path)
    parser.add_argument('result', type=Path)
    args = parser.parse_args()
    original = json.loads(args.result.read_text())
    wall_vertex = json.loads(args.tags.read_text())['interface'][0][0]
    auditor = Path(__file__).with_name('audit_svmultiphysics_pipe_fluid_probe.py')
    with tempfile.TemporaryDirectory(prefix='heart-pipe-probe-mutations-') as temporary:
        directory = Path(temporary)
        for kind in ('wall_velocity', 'reported_flux', 'pressure_shape', 'nonfinite_pressure'):
            corrupted = copy.deepcopy(original)
            step = corrupted['step']
            if kind == 'wall_velocity':
                step['velocity'][wall_vertex][0] = 1.0
            elif kind == 'reported_flux':
                step['inlet_flux'] += 1.0
            elif kind == 'pressure_shape':
                step['pressure'].pop()
            else:
                step['pressure'][0] = float('nan')
            path = directory / (kind + '.json')
            path.write_text(json.dumps(corrupted))
            result = subprocess.run([sys.executable, str(auditor), str(args.fluid), str(args.tags),
                                     str(path), str(directory / (kind + '-audit.json'))],
                                    capture_output=True, check=False)
            if result.returncode == 0:
                raise RuntimeError(kind + ' mutation was accepted')
            print(kind + ' mutation rejected')


if __name__ == '__main__':
    main()
