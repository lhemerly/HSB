#!/usr/bin/env python3
"""Check exact recorded default fields across two specified synthetic runs."""
import hashlib
import json
import struct
import sys
from pathlib import Path


def same_bits(left, right):
    if type(left) is not type(right):
        return False
    if isinstance(left, float):
        return struct.pack('!d', left) == struct.pack('!d', right)
    if isinstance(left, list):
        return len(left) == len(right) and all(same_bits(a, b) for a, b in zip(left, right))
    if isinstance(left, dict):
        return left.keys() == right.keys() and all(same_bits(left[k], right[k]) for k in left)
    return left == right


def audit(old_path, new_path):
    old_path, new_path = Path(old_path), Path(new_path)
    old, new = json.loads(old_path.read_text()), json.loads(new_path.read_text())
    checks = {'final': same_bits(old['final'], new['final']),
              'steps': same_bits(old['steps'], new['steps']),
              'frames': same_bits(old['wall_shear']['history_frames'], new['wall_shear']['history_frames']),
              'retry': same_bits(old['retry'], new['retry']),
              'new_kinetic_selection_empty': new['initial']['kinetic_pressure_faces'] == []}
    if not all(checks.values()):
        raise ValueError(f'default control changed: {checks}')
    return {'checks_passed': True, 'checks': checks,
            'input_sha256': [hashlib.sha256(p.read_bytes()).hexdigest() for p in (old_path, new_path)],
            'scope': 'Recorded numerical fields in two specified synthetic 20 ms runs; not a universal compatibility proof.'}


if __name__ == '__main__':
    result = audit(sys.argv[1], sys.argv[2])
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('default recorded fields match bitwise')
