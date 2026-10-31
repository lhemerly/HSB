#!/usr/bin/env python3
"""Exercise the independently constructed branch reference and input map."""
import json
from pathlib import Path
import unittest

import compare_svzerod_branch as branch


class BranchGuards(unittest.TestCase):
    def test_initial_conditions_and_flow_balance(self):
        s=branch.states(0.,1.2,1.,0.,0.)
        self.assertAlmostEqual(s[0]+s[1]+s[2],3.3)
        self.assertAlmostEqual(s[3],.7)
        self.assertAlmostEqual(s[4],1.)
        self.assertAlmostEqual(s[5],1.2)
        self.assertAlmostEqual(sum(s[6:9]),0.)
        root=Path(__file__).resolve().parent.parent
        fixture=root/'crates/hemo-solver-0d/tests/fixtures/svzerod-two-chamber.json'
        config=branch.configuration(json.loads(fixture.read_text()))
        self.assertEqual(config['simulation_parameters']['rho_infty'],0.)
        self.assertEqual(len(config['junctions']),6)
        self.assertEqual([v['name'] for v in config['valves']],['V'])
        for name,value in [('flow:A:V',s[6]),('flow:J0:RB',-s[7]),('flow:J0:RC',-s[8]),
                           ('flow:LB:Jret',0.),('flow:LC:Jret',0.)]:
            self.assertAlmostEqual(config['initial_condition'][name],value)

    def test_reference_reverses_valve_direction_and_rejects_nonfinite(self):
        for a,b in [(1.2,1.),(2.,1.),(.6,1.)]:
            s=branch.states(0.,a,b,0.,0.)
            self.assertAlmostEqual(sum(s[6:9]),0.)
        self.assertGreater(branch.states(0.,2.,1.,0.,0.)[6],0.)
        self.assertLess(branch.states(0.,.6,1.,0.,0.)[6],0.)
        rows=[branch.states(0.,1.2,1.,0.,0.)]
        self.assertTrue(all(v==0 for v in branch.errors(rows,rows).values()))
        invalid=[tuple(float('nan') for _ in branch.FIELDS)]
        with self.assertRaises(ValueError):branch.errors(rows,invalid)


if __name__=='__main__':unittest.main()
