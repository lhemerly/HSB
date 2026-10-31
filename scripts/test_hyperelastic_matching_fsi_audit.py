#!/usr/bin/env python3
"""Confirm the matching-FSI auditor rejects corrupted physical ledgers."""
import argparse
import copy
import json
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('trace', type=Path)
    args = parser.parse_args()
    original = json.loads(args.trace.read_text())
    for mutation in ('displacement', 'velocity', 'force', 'stage_reaction', 'endpoint_history'):
        trace = copy.deepcopy(original)
        step = trace['runs'][1]['steps'][0]
        node = trace['interface_faces'][0]['fluid_nodes'][0]
        if mutation == 'displacement':
            step['displacement_m'][0][0] += 0.01
        elif mutation == 'velocity':
            step['velocity_m_s'][0][0] += 0.01
        elif mutation == 'force':
            step['force_n'][0][0] += 0.01
        elif mutation == 'stage_reaction':
            step['fluid_stage_momentum_residual_n'][node][0] += 0.01
        else:
            step['fluid_endpoint_momentum_residual_n'][node][0] += 0.01
        with tempfile.TemporaryDirectory(prefix='heart-hyperelastic-fsi-mutation-') as tmp:
            path = Path(tmp) / 'trace.json'
            path.write_text(json.dumps(trace))
            result = subprocess.run(['python3', 'scripts/audit_hyperelastic_matching_fsi.py',
                                     str(path), str(Path(tmp) / 'audit.json')],
                                    capture_output=True, text=True, check=False)
            if result.returncode == 0 or 'independent finite-strain FSI audit failed' not in result.stderr:
                raise RuntimeError(mutation + ' not rejected as expected: ' + result.stderr)
        print(mutation, 'mutation rejected')


if __name__ == '__main__':
    main()
