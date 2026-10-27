#!/usr/bin/env python3
"""Test rejection of altered and incomplete residual decompositions."""
import copy
import json
from pathlib import Path
import unittest
from audit_vessel_energy_decomposition import audit


class DecompositionAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=json.loads(Path('data/vessel-energy-decomposition-v1/trajectory.json').read_text())
        cls.old=json.loads(Path('data/cavity-vessel-stage-energy-v1/trajectory.json').read_text())
    def test_recorded_passes(self): self.assertTrue(audit(self.data,self.old)['passed'])
    def test_changed_term_fails(self):
        data=copy.deepcopy(self.data);data['records'][0]['decomposition']['chain']+=1e-10
        self.assertFalse(audit(data,self.old)['passed'])
    def test_changed_storage_gap_fails(self):
        data=copy.deepcopy(self.data);data['records'][0]['decomposition']['storage_gap']+=1e-10
        self.assertFalse(audit(data,self.old)['passed'])
    def test_nonfinite_rejected(self):
        data=copy.deepcopy(self.data);data['records'][0]['decomposition']['flux_boundary']=float('nan')
        with self.assertRaises(ValueError):audit(data,self.old)
    def test_changed_physical_field_rejected(self):
        data=copy.deepcopy(self.data);data['records'][0]['state']['cells'][0]['area']*=1.01
        with self.assertRaises(ValueError):audit(data,self.old)
    def test_missing_step_rejected(self):
        data=copy.deepcopy(self.data);data['records'].pop()
        with self.assertRaises(ValueError):audit(data,self.old)


if __name__=='__main__':unittest.main()
