#!/usr/bin/env python3
"""Check the vessel-grid audit rejects corrupted and incomplete trajectories."""
import copy
import json
from pathlib import Path
import unittest

from audit_elastic_cavity_vessel_refinement import audit


class VesselAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.original = json.loads(Path('data/elastic-cavity-vessel-refinement-v1/trajectory.json').read_text())

    def test_real_trajectory_passes(self):
        self.assertTrue(audit(self.original)['passed'])

    def test_phase_flow_uses_two_cells_at_midpoint(self):
        result = audit(self.original)
        for run, observed in zip(self.original['runs'], result['runs'], strict=True):
            cells = run['records'][7]['state']['cells']
            count = len(cells)
            expected = (cells[count//2-1]['flow']+cells[count//2]['flow'])/2
            self.assertEqual(observed['phases'][0]['midpoint_flow_m3_s'], expected)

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

    def test_inconsistent_network_work_is_rejected(self):
        data = copy.deepcopy(self.original)
        data['runs'][2]['records'][0]['report']['network_attempts'] = 0
        self.assertFalse(audit(data)['passed'])

    def test_spatial_difference_gate_can_fail(self):
        data = copy.deepcopy(self.original)
        data['runs'][0]['records'][7]['state']['cells'][8]['flow'] += 4e-8
        self.assertFalse(audit(data)['passed'])


if __name__ == '__main__':
    unittest.main()
