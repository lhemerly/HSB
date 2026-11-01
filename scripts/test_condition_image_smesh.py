#!/usr/bin/env python3
"""Generated controls for image-grid conditioning and coordinate restoration."""
import contextlib
import hashlib
import io
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

import condition_image_smesh as conditioning


class Conditioning(unittest.TestCase):
    def test_round_trip_and_non_lattice_rejection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            seg = root / 'seg'
            seg.mkdir()
            mask = b'NRRD0005\ntype: uchar\ndimension: 3\nspace: left-posterior-superior\nsizes: 2 2 2\nspace directions: (2,0,0) (0,3,0) (0,0,4)\nspace units: "mm" "mm" "mm"\nencoding: raw\nspace origin: (0,0,0)\n\n' + bytes(8)
            (seg / 'mask.nrrd').write_bytes(mask)
            (seg / 'import.json').write_text(json.dumps({'mask': {'sha256': hashlib.sha256(mask).hexdigest(), 'dimensions': [2,2,2], 'origin_lps_m': [0,0,0]}, 'input': {'axes_lps_m': [[.002,0,0],[0,.003,0],[0,0,.004]]}}))
            source = root / 'world.smesh'
            source.write_text('4 3 0 0\n0 0 0 0\n1 .002 0 0\n2 0 .003 0\n3 0 0 .004\n4 0\n3 0 2 1\n3 0 1 3\n3 0 3 2\n3 1 2 3\n0\n0\n')
            prepared = root / 'prepared'
            with contextlib.redirect_stdout(io.StringIO()):
                conditioning.prepare(SimpleNamespace(source=source, segmentation=seg, output=prepared))
            self.assertEqual(prepared.stat().st_mode & 0o777, 0o700)
            normalized, _ = conditioning.source(prepared / 'source.smesh')
            self.assertEqual(normalized.tolist(), [[0,0,0],[2,0,0],[0,2,0],[0,0,2]])
            prefix = root / 'output'
            (root / 'output.node').write_text('5 3 0 0\n0 0 0 0\n1 2 0 0\n2 0 2 0\n3 0 0 2\n4 .5 .5 .5\n')
            (root / 'output.ele').write_text('0 4 0\n')
            (root / 'output.face').write_text('0 0\n')
            restored = root / 'restored'
            with contextlib.redirect_stdout(io.StringIO()):
                conditioning.restore(SimpleNamespace(source=source, preparation=prepared, mesh_prefix=prefix, output=restored))
            iterator = iter(conditioning.rows(restored / 'mesh.node'))
            actual = conditioning.points(iterator, next(iterator))
            self.assertEqual(actual[4].tolist(), [.0005,.00075,.001])
            source.write_text(source.read_text().replace('.002 0 0', '.0021 0 0'))
            invalid = root / 'invalid'
            with self.assertRaisesRegex(ValueError, 'lattice'):
                conditioning.prepare(SimpleNamespace(source=source, segmentation=seg, output=invalid))
            self.assertFalse(invalid.exists())


if __name__ == '__main__':
    unittest.main()
