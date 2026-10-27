#!/usr/bin/env python3
"""Check the exchange audit rejects corrupted and incomplete trajectories."""
import copy
import json
from pathlib import Path
import unittest

from audit_elastic_cavity_exchange_refinement import audit


class ExchangeAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.original = json.loads(Path('data/elastic-cavity-exchange-refinement-v1/trajectory.json').read_text())

    def test_real_trajectory_passes(self):
        self.assertTrue(audit(self.original)['passed'])

    def test_corrupt_cell_area_fails_volume_reconstruction(self):
        data = copy.deepcopy(self.original)
        data['runs'][0]['records'][0]['state']['cells'][0]['area'] += 1e-7
        self.assertFalse(audit(data)['passed'])

    def test_corrupt_source_fails_ledger(self):
        data = copy.deepcopy(self.original)
        data['runs'][1]['records'][1]['report']['source_volume'] += 1e-10
        self.assertFalse(audit(data)['passed'])

    def test_changed_initial_pressure_fails_fixed_plan(self):
        data = copy.deepcopy(self.original)
        data['runs'][0]['initial']['compartment_pressures'][0] += 0.01
        self.assertFalse(audit(data)['passed'])

    def test_failed_and_truncated_run_cannot_pass(self):
        data = copy.deepcopy(self.original)
        data['runs'][3]['records'].pop()
        data['runs'][3]['failure'] = {'cause':'injected'}
        self.assertFalse(audit(data)['passed'])

    def test_nonfinite_report_is_rejected(self):
        data = copy.deepcopy(self.original)
        data['runs'][2]['records'][0]['report']['source_volume'] = float('nan')
        with self.assertRaises(ValueError):
            audit(data)

    def test_exchange_difference_gate_can_fail(self):
        data = copy.deepcopy(self.original)
        data['runs'][0]['records'][1]['state']['cells'][8]['flow'] += 1e-8
        self.assertFalse(audit(data)['passed'])


if __name__ == '__main__':
    unittest.main()
