#!/usr/bin/env python3
"""Generated controls for verified build-source copying; no actual upstream run."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from verify_upstream_build_source import verify


class SourceCopy(unittest.TestCase):
    def test_tampering_and_unlisted_build_code_do_not_enter_copy(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / 'source'
            source.mkdir()
            data = b'project(Pinned)\n'
            (source / 'CMakeLists.txt').write_bytes(data)
            (source / 'unlisted.cmake').write_text('message(FATAL_ERROR injected)')
            sha = hashlib.sha1(b'blob ' + str(len(data)).encode() + b'\0' + data).hexdigest()
            manifest = root / 'manifest.json'
            record = {'schema': 'heart-upstream-build-source-v1', 'repository': 'generated/control',
                      'revision': 'generated', 'files': [{'path': 'CMakeLists.txt', 'size': len(data),
                                                        'mode': '100644', 'git_blob_sha1': sha}]}
            manifest.write_text(json.dumps(record))
            copied = root / 'copied'
            self.assertEqual(verify(manifest, source, copied)['files_verified'], 1)
            self.assertEqual((copied / 'CMakeLists.txt').read_bytes(), data)
            self.assertFalse((copied / 'unlisted.cmake').exists())
            with self.assertRaises(FileExistsError):
                verify(manifest, source, copied)
            (source / 'CMakeLists.txt').write_bytes(data.replace(b'Pinned', b'Edited'))
            rejected = root / 'rejected'
            with self.assertRaisesRegex(ValueError, 'Git blob mismatch'):
                verify(manifest, source, rejected)
            self.assertFalse(rejected.exists())
            record['files'][0]['path'] = '../CMakeLists.txt'
            manifest.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError, 'invalid or repeated'):
                verify(manifest, source)


if __name__ == '__main__':
    unittest.main()
