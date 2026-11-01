#!/usr/bin/env python3
"""Test endpoint policies without publishing or requiring participant data."""
import contextlib
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import prepare_tunedal_pilot as pilot


class EndpointPolicies(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.source = self.base / 'input.mat'
        self.source.write_bytes(b'synthetic stub for hash check')
        self.times = tuple(i / 39 for i in range(40))
        self.inlet = (4.0,) + (10.0,) * 38 + (34.0,)
        matrix = lambda values: ((40, 3), self.times + values + (0.0,) * 40)
        scalar = lambda value: ((1, 1), (value,))
        self.structs = {
            'data': {'AV': matrix(self.inlet), 'AC': matrix((8.0,) * 40), 'time': ((1, 40), self.times), 'SBP': scalar(120.0), 'DBP': scalar(80.0)},
            'paramdata': {'T': scalar(1.0), 'AV_Flow': ((1, 40), self.inlet), 'Caa': scalar(0.3)},
        }

    def prepare(self, out, *flags):
        args = ['prepare_tunedal_pilot.py', str(self.source), str(out), '--source-sha256', hashlib.sha256(self.source.read_bytes()).hexdigest(), '--source-url', 'synthetic-test', *flags]
        with patch.object(sys, 'argv', args), patch.object(pilot, 'read_structs', return_value=self.structs), contextlib.redirect_stdout(io.StringIO()):
            pilot.main()

    def wave(self, path):
        with path.open(newline='') as stream:
            return [float(row['value']) for row in csv.DictReader(stream)]

    def test_strict_rejects_and_opt_in_preserves_recorded_samples(self):
        strict = self.base / 'strict'
        with self.assertRaisesRegex(ValueError, 'gap exceeds'):
            self.prepare(strict)
        self.assertFalse(strict.exists())
        out = self.base / 'acknowledged'
        self.prepare(out, '--acknowledge-discontinuous-inlet')
        record = json.loads((out / 'preparation.json').read_text())
        self.assertEqual(self.wave(out / 'valve.csv'), list(self.inlet))
        self.assertEqual(record['endpoint_tolerance_ml_per_s'], 30.0)
        self.assertEqual(record['integrated_inlet_volume_change_ml'], 0.0)
        self.assertEqual(record['imposed_waveform'], 'valve.csv')

    def test_closure_changes_only_endpoints_and_records_volume(self):
        out = self.base / 'closed'
        self.prepare(out, '--close-inlet-endpoints')
        raw, edited = self.wave(out / 'valve.csv'), self.wave(out / 'valve-closed.csv')
        self.assertEqual(raw, list(self.inlet))
        self.assertEqual(edited[1:-1], raw[1:-1])
        self.assertEqual((edited[0], edited[-1]), (19.0, 19.0))
        record = json.loads((out / 'preparation.json').read_text())
        self.assertEqual(record['first_endpoint_adjustment_ml_per_s'], 15.0)
        self.assertEqual(record['last_endpoint_adjustment_ml_per_s'], -15.0)
        self.assertEqual(record['imposed_endpoint_gap_ml_per_s'], 0.0)
        self.assertEqual(record['imposed_waveform'], 'valve-closed.csv')
        self.assertAlmostEqual(record['integrated_inlet_volume_change_ml'], 0.0, places=12)
        config = json.loads((out / 'inlet-config.json').read_text())
        self.assertEqual(config['endpoint_tolerance_case_units'], 0.0)
        self.assertEqual(out.stat().st_mode & 0o777, 0o700)
        self.assertTrue(all(f.stat().st_mode & 0o777 == 0o600 for f in out.iterdir()))

    def test_policies_are_mutually_exclusive(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.prepare(self.base / 'conflict', '--acknowledge-discontinuous-inlet', '--close-inlet-endpoints')
        self.assertFalse((self.base / 'conflict').exists())


if __name__ == '__main__':
    unittest.main()
