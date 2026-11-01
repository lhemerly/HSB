#!/usr/bin/env python3
"""Verify every file in the pinned public svMultiPhysics pipe input set."""
import hashlib
import json
from pathlib import Path, PurePosixPath
import sys

MANIFEST_SHA = '340fb7b196e1024302052ca83d02abc49795caec3979b38d322853170712a411'
REVISION = '100b5ac4ea54e501e7750efb669339c63963fc14'
ALLOWED = {'README.md', 'solver.xml', 'result_005.vtu'} | {
    'mesh/' + domain + '/' + name
    for domain, names in {
        'fluid': ['mesh-complete.mesh.vtu', 'mesh-surfaces/start.vtp',
                  'mesh-surfaces/end.vtp', 'mesh-surfaces/interface.vtp'],
        'solid': ['mesh-complete.mesh.vtu', 'mesh-surfaces/start.vtp',
                  'mesh-surfaces/end.vtp', 'mesh-surfaces/interface.vtp',
                  'mesh-surfaces/outside.vtp'],
    }.items() for name in names
}


def verify(manifest_path, case_dir, strict=True):
    raw = manifest_path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != MANIFEST_SHA:
        raise ValueError('pinned manifest mismatch')
    manifest = json.loads(raw)
    if manifest['commit'] != REVISION or manifest['case'] != 'tests/cases/fsi/pipe_3d':
        raise ValueError('unexpected case revision')
    expected = dict(manifest['files'])
    expected['result_005.vtu'] = manifest['result_005']
    if set(expected) != ALLOWED or case_dir.is_symlink() or not case_dir.is_dir():
        raise ValueError('invalid case or inventory')
    observed = set()
    for path in case_dir.rglob('*'):
        if path.is_symlink():
            raise ValueError('symlink in case')
        if path.is_file():
            observed.add(path.relative_to(case_dir).as_posix())
        elif not path.is_dir():
            raise ValueError('non-regular case item')
    if (strict and observed != ALLOWED) or (not strict and not ALLOWED.issubset(observed)):
        raise ValueError('case inventory mismatch')
    for name in sorted(ALLOWED):
        path = PurePosixPath(name)
        entry = expected[name]
        if path.is_absolute() or '..' in path.parts or not 0 < entry['size'] <= 1_000_000:
            raise ValueError('invalid manifest entry')
        item = case_dir.joinpath(*path.parts)
        if item.stat().st_size != entry['size']:
            raise ValueError(f'size mismatch: {name}')
        if hashlib.sha256(item.read_bytes()).hexdigest() != entry['sha256']:
            raise ValueError(f'hash mismatch: {name}')
    return len(ALLOWED)

if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('usage: verify_svmultiphysics_pipe_inputs.py MANIFEST CASE_DIRECTORY')
    print('verified', verify(Path(sys.argv[1]),Path(sys.argv[2])), 'pinned public case files')
