#!/usr/bin/env python3
"""Check malformed stage kinetic trajectories are rejected."""
import copy
import json
from pathlib import Path
import unittest
from audit_cavity_stage_kinetic import audit


class StageKineticAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=json.loads(Path('data/cavity-stage-kinetic-v1/trajectory.json').read_text())
        cls.old=json.loads(Path('data/cavity-stage-energy-v1/trajectory.json').read_text())
    def test_recorded_trajectory_passes(self):
        self.assertTrue(audit(self.data,self.old)['passed'])
    def test_altered_kinetic_breaks_total_identity(self):
        data=copy.deepcopy(self.data);data['records'][0]['stage']['vessel_kinetic_work']+=1e-12
        self.assertFalse(audit(data,self.old)['passed'])
    def test_altered_existing_stage_field_is_rejected(self):
        data=copy.deepcopy(self.data);data['records'][0]['stage']['source_work']+=1e-12
        with self.assertRaises(ValueError): audit(data,self.old)
    def test_altered_port_resistance_is_rejected(self):
        data=copy.deepcopy(self.data);data['records'][0]['state']['ports'][0]['outward_flow']+=1e-8
        with self.assertRaises(ValueError): audit(data,self.old)
    def test_nonfinite_kinetic_is_rejected(self):
        data=copy.deepcopy(self.data);data['records'][0]['stage']['vessel_kinetic_work']=float('nan')
        with self.assertRaises(ValueError): audit(data,self.old)
    def test_old_state_mismatch_is_rejected(self):
        old=copy.deepcopy(self.old);old['records'][0]['state']['cavity_pressure']+=.01
        with self.assertRaises(ValueError): audit(self.data,old)


if __name__=='__main__': unittest.main()
