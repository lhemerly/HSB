#!/usr/bin/env python3
"""Check the CEPS stimulus preflight and its failure guards on an exported mesh."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import audit_ceps_br77_stimulus as audit
import prepare_ceps_br77_stimulus as prepare

SOURCE = Path(sys.argv[1]).resolve() if len(sys.argv) == 2 else None


class StimulusPreparation(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.output = self.base / 'out'
        prepare.prepare(SOURCE, self.output)

    def rehash(self, name, key):
        path = self.output / 'manifest.json'
        data = json.loads(path.read_text())
        data[key] = hashlib.sha256((self.output / name).read_bytes()).hexdigest()
        path.write_text(json.dumps(data))

    def test_candidate_matches_physical_projection(self):
        result = audit.audit(SOURCE, self.output)
        self.assertEqual(result['audit'], 'passed')
        self.assertLess(result['max_fraction_error'], 1e-12)
        self.assertFalse(result['ceps_executed'])

    def test_wrong_amplitude_rejected_even_with_updated_hash(self):
        path = self.output / 'stimulus.yaml'
        path.write_text(path.read_text().replace('amplitude: 12.5', 'amplitude: 13.5', 1))
        self.rehash(path.name, 'stimulus_yaml_sha256')
        with self.assertRaises(ValueError):
            audit.audit(SOURCE, self.output)

    def test_point_label_tampering_rejected_even_with_updated_hash(self):
        path = self.output / 'slab-point-stimulus.vtk'
        text = path.read_text()
        prefix, labels = text.rsplit('LOOKUP_TABLE default\n', 1)
        values = labels.splitlines()
        index = next(i for i, x in enumerate(values) if x != '-1')
        removed = int(values[index])
        values[index] = '-1'
        path.write_text(prefix + 'LOOKUP_TABLE default\n' + '\n'.join(values) + '\n')
        self.rehash(path.name, 'candidate_vtk_sha256')
        manifest_path = self.output / 'manifest.json'
        manifest = json.loads(manifest_path.read_text())
        next(g for g in manifest['classes'] if g['attribute'] == removed)['nodes'] -= 1
        manifest_path.write_text(json.dumps(manifest))
        with self.assertRaises(ValueError):
            audit.audit(SOURCE, self.output)

    def test_manifest_classes_are_verified(self):
        path = self.output / 'manifest.json'
        data = json.loads(path.read_text())
        data['classes'][0]['nodes'] += 1
        path.write_text(json.dumps(data))
        with self.assertRaises(ValueError):
            audit.audit(SOURCE, self.output)

    def test_existing_output_rejected(self):
        with self.assertRaises(FileExistsError):
            prepare.prepare(SOURCE, self.output)

    def test_source_corruption_rejected(self):
        copied = self.base / 'source'
        shutil.copytree(SOURCE, copied)
        with (copied / 'slab.vtu').open('a') as stream:
            stream.write('corrupt')
        with self.assertRaises(subprocess.CalledProcessError):
            prepare.prepare(copied, self.base / 'another')


if __name__ == '__main__':
    if SOURCE is None:
        raise SystemExit('usage: test_ceps_br77_stimulus.py EXPORTED_SLAB')
    unittest.main(argv=[sys.argv[0]], verbosity=2)
