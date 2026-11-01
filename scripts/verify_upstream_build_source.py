#!/usr/bin/env python3
"""Verify or copy a pinned upstream build-source selection, without network access."""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath


def unique(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError('duplicate manifest key')
        result[key] = value
    return result


def verify(manifest_path, source, copy_to=None):
    raw = manifest_path.read_bytes()
    if len(raw) > 8_000_000:
        raise ValueError('manifest size limit')
    manifest = json.loads(raw, object_pairs_hook=unique)
    entries = manifest.get('files', [])
    if (manifest.get('schema') != 'heart-upstream-build-source-v1'
            or not isinstance(entries, list) or not 1 <= len(entries) <= 10_000):
        raise ValueError('invalid build-source manifest')
    source = source.resolve(strict=True)
    checked, seen, total = [], set(), 0
    for item in entries:
        name = item['path']
        path = PurePosixPath(name)
        if (not name or path.is_absolute() or '..' in path.parts
                or path.as_posix() != name or name in seen
                or item['mode'] not in ('100644', '100755')
                or not isinstance(item['size'], int) or not 0 <= item['size'] <= 20_000_000):
            raise ValueError('invalid or repeated source entry')
        seen.add(name)
        input_path = (source / name).resolve(strict=True)
        if not input_path.is_relative_to(source) or not input_path.is_file():
            raise ValueError('source path is not a contained regular file')
        with input_path.open('rb') as stream:
            data = stream.read(item['size'] + 1)
        if len(data) != item['size']:
            raise ValueError('source length mismatch: ' + name)
        total += len(data)
        if total > 256_000_000:
            raise ValueError('total source size limit')
        actual = hashlib.sha1(b'blob ' + str(len(data)).encode() + b'\0' + data).hexdigest()
        if actual != item['git_blob_sha1']:
            raise ValueError('source Git blob mismatch: ' + name)
        checked.append((item, data))
    # Validate the whole selection before creating a destination. Unlisted files
    # never enter the private build-source tree, including unlisted CMake files.
    if copy_to is not None:
        copy_to.mkdir(mode=0o700)
        for item, data in checked:
            destination = copy_to / item['path']
            destination.parent.mkdir(parents=True, exist_ok=True)
            with destination.open('xb') as stream:
                stream.write(data)
            destination.chmod(0o700 if item['mode'] == '100755' else 0o600)
    return {'schema': 'heart-upstream-build-source-verification-v1',
            'repository': manifest['repository'], 'revision': manifest['revision'],
            'manifest_sha256': hashlib.sha256(raw).hexdigest(),
            'files_verified': len(checked), 'bytes_verified': total,
            'copy_scope': 'only listed verified blobs; no unlisted source files copied',
            'identity_limits': 'manifest and hashes record identity; not source authentication or simulation validation'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('manifest', type=Path)
    parser.add_argument('source', type=Path)
    parser.add_argument('--copy-to', type=Path)
    args = parser.parse_args()
    os.umask(0o077)
    print(json.dumps(verify(args.manifest, args.source, args.copy_to), indent=2))


if __name__ == '__main__':
    main()
