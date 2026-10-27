#!/usr/bin/env python3
"""Check stage-work audit rejects incorrect or incomplete data."""
import copy
import json
from pathlib import Path
import unittest
from audit_cavity_stage_energy import audit


class StageAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=json.loads(Path('data/cavity-stage-energy-v1/trajectory.json').read_text())
    def test_recorded_trajectory(self):
        self.assertTrue(audit(self.data)['passed'])
    def test_altered_work_fails(self):
        data=copy.deepcopy(self.data);data['records'][0]['stage']['source_work']+=1e-10
        self.assertFalse(audit(data)['passed'])
    def test_altered_port_work_fails(self):
        data=copy.deepcopy(self.data);data['records'][0]['stage']['vessel_pressure_work']+=1e-10
        self.assertFalse(audit(data)['passed'])
    def test_nonfinite_rejected(self):
        data=copy.deepcopy(self.data);data['records'][0]['stage']['source_work']=float('nan')
        with self.assertRaises(ValueError): audit(data)
    def test_missing_step_rejected(self):
        data=copy.deepcopy(self.data);data['records'].pop()
        with self.assertRaises(ValueError): audit(data)
    def test_invalid_passive_power_rejected(self):
        data=copy.deepcopy(self.data);data['records'][0]['stage']['circuit_resistor_loss']=-1e-12
        with self.assertRaises(ValueError): audit(data)


if __name__=='__main__': unittest.main()
