#!/usr/bin/env python3
"""Check the independent checkpoint audit against rehashed inconsistent histories."""
import hashlib
import json
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 4:
        raise SystemExit('usage: test_objective_midpoint_checkpoint_audit.py FIXTURE_DIR RESTART_DIR OUTPUT_JSON')
    fixture, source = Path(sys.argv[1]), Path(sys.argv[2])
    auditor = Path(__file__).with_name('audit_objective_midpoint_checkpoint.py')
    data = (source / 'split.bin').read_bytes()
    hlen, ilen = struct.unpack_from('<QQ', data, 48)
    history = json.loads(data[64:64 + hlen])
    inner = data[64 + hlen:64 + hlen + ilen]
    result = {}
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        for name in ('time', 'fluid_residual', 'wall', 'structural_load', 'external_force'):
            dest = root / name
            shutil.copytree(source, dest)
            h = json.loads(json.dumps(history))
            if name == 'time':
                h['step']['dt_s'] *= 2
            elif name == 'fluid_residual':
                h['old_fluid_residual_n'][0][0] += 0.01
            elif name == 'wall':
                h['step']['old_wall_velocity'][0][0] += 0.01
            elif name == 'structural_load':
                h['endpoint_structural_force_n'][0][0] += 0.01
            else:
                h['endpoint_external_force_n'][0][0] += 0.01
            encoded = json.dumps(h, separators=(',', ':')).encode()
            payload = data[:48] + struct.pack('<QQ', len(encoded), len(inner)) + encoded + inner
            (dest / 'split.bin').write_bytes(payload + hashlib.sha256(payload).digest())
            run = subprocess.run([sys.executable, str(auditor), str(fixture), str(dest), str(root / 'out.json')],
                                 capture_output=True, text=True, check=False)
            result[name] = {'rejected': run.returncode != 0, 'assertion': 'AssertionError' in run.stderr}
            if not result[name]['rejected'] or not result[name]['assertion']:
                raise RuntimeError(f'audit failed to reject {name}: {run.stderr}')
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print('five rehashed checkpoint corruptions rejected')


if __name__ == '__main__':
    main()
