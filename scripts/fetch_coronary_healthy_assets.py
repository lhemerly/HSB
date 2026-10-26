#!/usr/bin/env python3
"""Acquire the preflight-pinned healthy coronary archives without extracting them."""
import argparse
import datetime
import hashlib
import json
from pathlib import Path
import time
import urllib.request
import zipfile

PREFLIGHT = Path('data/coronary-velocity-gate-validation/research/healthy-preflight/inspection.json')


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); args.output.mkdir(parents=True, exist_ok=False)
    preflight = json.loads(PREFLIGHT.read_text())
    assert len(preflight['records']) == 2
    record = {'schema': 'hemo-coronary-healthy-acquisition-v1',
              'case': '0066_H_CORO_H', 'split': 'training_candidate',
              'preflight_sha256': sha(PREFLIGHT), 'script_sha256': sha(__file__),
              'publisher_catalog_commit': '7a1c17dfc9ce4b34eec587fd12f709e8e7baea4e',
              'publisher_sha256_available': False, 'assets': [],
              'pressure_velocity_arrays_decoded': False, 'evaluation_assets_loaded': False,
              'physical_units_verified': False, 'timestamps_verified': False,
              'scientific_acceptance': False}
    for item in preflight['records']:
        started = time.monotonic(); url = item['url']; size = item['catalog_bytes']
        assert url.startswith('https://www.vascularmodel.com/') and '0066_H_CORO_H' in url
        assert item['metadata_complete'] and 0 < size <= 5_000_000_000
        etag = item['requests'][0]['etag']; assert etag
        destination = args.output/Path(url).name; partial = destination.with_suffix('.zip.partial')
        row = {'url': url, 'path': str(destination), 'expected_bytes': size,
               'expected_etag': etag, 'started_utc': datetime.datetime.now(datetime.timezone.utc).isoformat()}
        record['assets'].append(row)
        try:
            request = urllib.request.Request(url, headers={'If-Match': etag, 'Accept-Encoding': 'identity'})
            with urllib.request.urlopen(request, timeout=30) as response:
                assert response.status == 200 and int(response.headers['Content-Length']) == size
                assert response.headers['ETag'] == etag
                row['headers'] = dict(response.headers); total = 0; digest = hashlib.sha256(); reported = 0
                with partial.open('xb') as output:
                    while chunk := response.read(4*1024*1024):
                        total += len(chunk); assert total <= size
                        output.write(chunk); digest.update(chunk)
                        if total-reported >= 256*1024*1024:
                            print(json.dumps({'asset': destination.name, 'bytes': total, 'expected': size}), flush=True)
                            reported = total
                assert total == size
            assert not destination.exists(); partial.rename(destination)
            row.update(bytes=total, sha256=digest.hexdigest())
            with zipfile.ZipFile(destination) as archive:
                members = [{'name': m.filename, 'bytes': m.file_size, 'compressed_bytes': m.compress_size,
                            'crc32': f'{m.CRC:08x}', 'compression': m.compress_type} for m in archive.infolist()]
                assert members == item['members']
                assert len(members) <= 200 and sum(m['bytes'] for m in members) <= 7_000_000_000
                assert all(m['bytes'] <= 6_500_000_000 for m in members)
                # Streaming outer-ZIP CRC verification; no VTK field or image array is decoded.
                assert archive.testzip() is None
            row.update(zip_crc_verified=True, members=members, completed=True,
                       wall_seconds=time.monotonic()-started)
            print(json.dumps({k: v for k, v in row.items() if k not in ['members', 'headers']}), flush=True)
        except Exception as error:
            row.update(completed=False, error_type=type(error).__name__, error=str(error))
            raise
        finally:
            (args.output/'acquisition.json').write_text(json.dumps(record, indent=2)+'\n')


if __name__ == '__main__':
    main()
