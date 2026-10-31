#!/usr/bin/env python3
"""Mutation checks for an observed native-interface trial."""
import argparse
import copy
import json
from pathlib import Path
import sys
import unittest

import audit_svzerod_native_coupling as audit

TRIAL=None


class AuditGuards(unittest.TestCase):
    def test_observed_trial_and_mutations(self):
        original=json.loads(TRIAL.read_text())
        self.assertTrue(all(audit.audit(original)['checks'].values()))
        mutations=[('replayed_ydot',0,1.,'replay'),('changed_y',1,50.,'state_binding'),
                   ('first_times',1,.001,'time_grid'),('changed_y',0,1.,'boundary_flows'),
                   ('initial_ydot',0,2.,'initial_state'),('second_y',1,100.,'exact_second')]
        for field,index,change,gate in mutations:
            trial=copy.deepcopy(original);trial[field][index]+=change
            with self.subTest(field=field,gate=gate):self.assertFalse(audit.audit(trial)['checks'][gate])
        trial=copy.deepcopy(original);trial['first_y'][0]=float('nan')
        with self.assertRaises(ValueError):audit.audit(trial)

    def test_exact_constant_flow_against_closed_form(self):
        import math
        pc=100.;q=2.;dt=.005;rd=1212.;tau=rd*.00015
        expected=pc*math.exp(-dt/tau)+rd*q*(1-math.exp(-dt/tau))+121*q
        self.assertAlmostEqual(audit.exact_pressure(pc,q,q,dt),expected,places=10)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('trial',type=Path);args=p.parse_args();TRIAL=args.trial
    unittest.main(argv=[sys.argv[0]])
