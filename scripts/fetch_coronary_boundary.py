#!/usr/bin/env python3
"""Acquire only the development/validation public coronary archives.

Publisher catalog sizes are checked; local SHA-256 receipts freeze downloaded
bytes. A local digest is not described as a publisher-supplied checksum.
"""
import csv
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import time
import urllib.request
import zipfile

MANIFEST = Path(__file__).with_name('coronary-boundary-assets.json')


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    global MANIFEST
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--manifest',type=Path,default=MANIFEST)
    MANIFEST=parser.parse_args().manifest
    manifest = json.loads(MANIFEST.read_text())
    root = Path(manifest['output_root'])
    root.mkdir(parents=True, exist_ok=True)
    assets = root / 'assets'; assets.mkdir(exist_ok=True)
    catalog = Path(manifest['catalog_root'])
    with (catalog / 'dataset/file_sizes.csv').open() as stream:
        sizes = {row[0]: int(row[1]) for row in csv.reader(stream) if row[1].isdigit()}
    records = []
    for item in manifest['cases']:
        if item['split'] == 'evaluation_reserved':
            continue
        case = item['case']
        for kind in ['project', 'result']:
            name = case + ('.zip' if kind == 'project' else '_3D_RIGID_VTU.zip')
            relative = 'svprojects/' + name if kind == 'project' else 'svresults/' + case + '/' + name
            assert sizes[relative] == item[kind + '_bytes']
            path = Path(item.get('reuse', assets)) / name
            receipt_path = assets / (name + '.receipt.json')
            if receipt_path.exists():
                previous = json.loads(receipt_path.read_text())
                assert path.stat().st_size == previous['bytes'] and sha(path) == previous['sha256']
                records.append(previous); continue
            assert not path.exists() or 'reuse' in item, 'unreceipted download requires reconciliation'
            url = 'https://www.vascularmodel.com/' + relative
            headers = {}
            start = time.monotonic()
            if 'reuse' in item:
                assert path.stat().st_size == item[kind + '_bytes'] and sha(path) == item[kind + '_sha256']
            else:
                assert shutil.disk_usage(root).free > 3*item[kind + '_bytes'] + 2_000_000_000
                request = urllib.request.Request(url, headers={'User-Agent': 'heart-research-checkpoint/1.0'})
                partial = path.with_suffix(path.suffix + '.partial')
                with urllib.request.urlopen(request, timeout=60) as response, partial.open('xb') as stream:
                    assert response.status == 200 and response.url == url
                    headers = {k: response.headers.get(k) for k in ['ETag', 'Last-Modified', 'Content-Length', 'Content-Type']}
                    if headers['Content-Length'] is not None:
                        assert int(headers['Content-Length']) == item[kind + '_bytes']
                    size = 0
                    while block := response.read(4*1024*1024):
                        size += len(block)
                        assert size <= item[kind + '_bytes']
                        stream.write(block)
                    assert size == item[kind + '_bytes']
                partial.rename(path)
            with zipfile.ZipFile(path) as archive:
                # Member payload CRC is checked later on each selected decode.
                members = [{'name': m.filename, 'bytes': m.file_size, 'compressed_bytes': m.compress_size, 'crc32': m.CRC} for m in archive.infolist()]
                assert len({m['name'] for m in members}) == len(members)
            record = {'case': case, 'split': item['split'], 'kind': kind, 'path': str(path), 'url': url,
                      'bytes': path.stat().st_size, 'sha256': sha(path), 'sha256_source': 'computed_locally',
                      'publisher_headers': headers, 'members': members, 'reused': 'reuse' in item,
                      'wall_seconds': time.monotonic()-start, 'manifest_sha256': sha(MANIFEST)}
            with receipt_path.open('x') as stream:
                json.dump(record, stream, indent=2); stream.write('\n')
            records.append(record)
            print(json.dumps({k: v for k, v in record.items() if k not in ['members']}), flush=True)
    result = {'manifest_sha256': sha(MANIFEST), 'catalog_sizes_sha256': sha(catalog/'dataset/file_sizes.csv'),
              'assets': records, 'evaluation_assets_acquired': False, 'field_arrays_decoded': False,
              'script_sha256': sha(__file__)}
    with (root/'acquisition.json').open('x') as stream:
        json.dump(result, stream, indent=2); stream.write('\n')
    shutil.copyfile(catalog/'LICENSE', root/'LICENSE')
    shutil.copyfile(__file__,root/'fetch_script.py')


if __name__ == '__main__':
    main()
