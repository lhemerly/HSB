#!/usr/bin/env python3
"""Check independent chamber and directional valve residual calculations."""
import unittest
import audit_svzerod_four_chamber_fields as audit


class EquationGuards(unittest.TestCase):
    def test_chamber_endpoint_activation(self):
        c={'type':'LinearElastanceChamber','values':{'Epass':1.,'Emax':3.,'Vrest':.5},
           'activation_function':{'type':'piecewise_cosine','contract_start':.1,'contract_duration':.2,
                                  'relax_start':.3,'relax_duration':.2}}
        self.assertAlmostEqual(audit.chamber_pressure(0.,1.,c,1.5),1.)
        self.assertAlmostEqual(audit.chamber_pressure(.3,1.,c,1.5),4.)
        self.assertAlmostEqual(audit.chamber_pressure(.5,1.,c,1.5),1.)

    def test_valve_residual_selects_pressure_direction(self):
        v={'params':{'Rmin':2.,'Rmax':10.}}
        self.assertEqual(audit.valve_residual(5.,1.,2.,v),0.)
        self.assertEqual(audit.valve_residual(1.,5.,-.4,v),0.)
        self.assertEqual(audit.valve_residual(1.,5.,-.2,v),-2.)


if __name__=='__main__':unittest.main()
