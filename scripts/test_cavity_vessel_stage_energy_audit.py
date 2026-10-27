#!/usr/bin/env python3
"""Check corruption rejection for vessel-stage energy accounting."""
import copy
import json
from pathlib import Path
import unittest
from audit_cavity_vessel_stage_energy import audit


class VesselEnergyAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=json.loads(Path('data/cavity-vessel-stage-energy-v1/trajectory.json').read_text())
        cls.old=json.loads(Path('data/cavity-stage-kinetic-v1/trajectory.json').read_text())
    def test_recorded(self): self.assertTrue(audit(self.data,self.old)['passed'])
    def test_altered_vessel_storage_fails(self):
        data=copy.deepcopy(self.data);data['records'][0]['vessel_energy']['final_elastic']+=1e-10
        self.assertFalse(audit(data,self.old)['passed'])
    def test_altered_port_work_fails(self):
        data=copy.deepcopy(self.data);data['records'][0]['vessel_energy']['boundary_kinetic']+=1e-10
        self.assertFalse(audit(data,self.old)['passed'])
    def test_negative_viscosity_rejected(self):
        data=copy.deepcopy(self.data);data['records'][0]['vessel_energy']['viscous']=-1e-10
        with self.assertRaises(ValueError):audit(data,self.old)
    def test_nonfinite_rejected(self):
        data=copy.deepcopy(self.data);data['records'][0]['vessel_energy']['residual']=float('nan')
        with self.assertRaises(ValueError):audit(data,self.old)
    def test_changed_cell_fails_energy_reconstruction(self):
        data=copy.deepcopy(self.data);data['records'][0]['state']['cells'][0]['area']*=1.1
        self.assertFalse(audit(data,self.old)['passed'])
    def test_missing_step_rejected(self):
        data=copy.deepcopy(self.data);data['records'].pop()
        with self.assertRaises(ValueError):audit(data,self.old)


if __name__=='__main__': unittest.main()
