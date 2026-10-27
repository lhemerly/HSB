#!/usr/bin/env python3
"""Analytical and corruption checks for the endpoint energy diagnostic."""
import copy
import json
import math
from pathlib import Path
import unittest

from audit_elastic_cavity_network_energy import A0, K, PREF, RHO, audit, measure, vessel_energy


class EnergyAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=json.loads(Path('data/elastic-cavity-network-energy-v1/trajectory.json').read_text())

    def test_real_case_passes(self):
        self.assertTrue(audit(self.data)['passed'])

    def test_tube_potential_derivative_is_pressure(self):
        for x in (-.02,0.,.03):
            area=A0*(1+x)**2
            h=1e-11
            plus=vessel_energy(area+h,0)[0]
            minus=vessel_energy(area-h,0)[0]
            self.assertTrue(math.isclose((plus-minus)/(2*h),PREF+K*x,rel_tol=1e-7,abs_tol=1e-8))
        self.assertEqual(vessel_energy(A0,0),(0.,0.))
        self.assertAlmostEqual(vessel_energy(A0,1e-8)[1],RHO*(1e-8)**2/(2*A0),places=20)

    def test_port_kinetic_flux_has_outward_sign(self):
        initial=copy.deepcopy(self.data['runs'][0]['initial'])
        for port in initial['ports']:
            port['outward_flow']=0.
            port['vessel_pressure']=port['compartment_pressure']
        port=initial['ports'][0]
        for flow in (1e-8,-1e-8):
            port['outward_flow']=flow
            port['vessel_pressure']=port['compartment_pressure']+1e6*flow
            area=A0*(1+(port['vessel_pressure']-PREF)/K)**2
            m=measure(initial)
            expected=.5*RHO*flow**3/area**2
            self.assertAlmostEqual(m['power']['port_kinetic_outflow'],expected,places=22)
            self.assertGreaterEqual(m['power']['port_resistors'],0)

    def test_equal_pressure_stationary_state_has_zero_power(self):
        state=copy.deepcopy(self.data['runs'][0]['initial'])
        state['compartment_pressures']=[.3,.3]
        state['compartment_volumes']=[1e-4+3.5e-7*.3,1e-4+7.5e-7*.3]
        state['cavity_pressure']=.3
        state['cavity_volume']=1+(1.3*.4/(1e6*.7))*.3
        for port in state['ports']:
            port['outward_flow']=0.
            port['vessel_pressure']=.3
            port['compartment_pressure']=.3
        observed=measure(state)
        self.assertTrue(all(value==0 for value in observed['power'].values()))

    def test_altered_port_is_rejected(self):
        data=copy.deepcopy(self.data)
        data['runs'][0]['records'][0]['state']['ports'][0]['outward_flow']+=1e-8
        self.assertFalse(audit(data)['passed'])

    def test_altered_wall_report_is_rejected(self):
        data=copy.deepcopy(self.data)
        data['runs'][1]['records'][0]['report']['wall_energy_change']+=1e-10
        self.assertFalse(audit(data)['passed'])

    def test_altered_source_is_rejected(self):
        data=copy.deepcopy(self.data)
        data['runs'][2]['records'][0]['report']['source_volume']+=1e-10
        self.assertFalse(audit(data)['passed'])

    def test_nonfinite_cell_is_rejected(self):
        data=copy.deepcopy(self.data)
        data['runs'][0]['records'][0]['state']['cells'][0]['flow']=float('nan')
        with self.assertRaises(ValueError): audit(data)

    def test_failed_or_truncated_is_not_a_pass(self):
        data=copy.deepcopy(self.data)
        data['runs'][3]['records'].pop();data['runs'][3]['failure']={'cause':'injected'}
        self.assertFalse(audit(data)['passed'])


if __name__=='__main__':
    unittest.main()
