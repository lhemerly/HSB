#!/usr/bin/env python3
"""Fetch and verify the pinned public svMultiPhysics pipe artifacts."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import urllib.request

REVISION = '100b5ac4ea54e501e7750efb669339c63963fc14'
CASE = 'tests/cases/fsi/pipe_3d/'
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


def fetch_data(url, expected):
    with urllib.request.urlopen(url, timeout=60) as response:
        data = response.read(expected['size'] + 1)
    if len(data) != expected['size'] or hashlib.sha256(data).hexdigest() != expected['sha256']:
        raise ValueError('size or SHA-256 mismatch')
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('new_output_directory', type=Path)
    args = parser.parse_args()
    receipt_file = Path(__file__).resolve().parent.parent / 'docs/evidence/svmultiphysics-pipe-reference.json'
    receipt = json.loads(receipt_file.read_text())
    if receipt['commit'] != REVISION or receipt['case'] != CASE.rstrip('/'):
        raise ValueError('unexpected upstream provenance')
    files = dict(receipt['files'])
    files['result_005.vtu'] = {k: receipt['result_005'][k] for k in ('sha256', 'size')}
    if set(files) != ALLOWED:
        raise ValueError('unexpected artifact inventory')
    args.new_output_directory.mkdir(parents=True, exist_ok=False)
    for name, expected in sorted(files.items()):
        path = PurePosixPath(name)
        if path.is_absolute() or '..' in path.parts or not 0 < expected['size'] <= 1_000_000:
            raise ValueError('invalid artifact path or size')
        host = 'raw.githubusercontent.com' if name in ('README.md', 'solver.xml') else 'media.githubusercontent.com/media'
        url = f'https://{host}/SimVascular/svMultiPhysics/{REVISION}/{CASE}{name}'
        data = fetch_data(url, expected)
        destination = args.new_output_directory.joinpath(*path.parts)
        destination.parent.mkdir(parents=True, exist_ok=True)
        with destination.open('xb') as stream:
            stream.write(data)
        print(name, 'verified')


if __name__ == '__main__':
    main()
