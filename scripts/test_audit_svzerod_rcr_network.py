#!/usr/bin/env python3
"""Check that independently audited coupled windows reject corrupted data."""
import argparse
import copy
from decimal import Decimal
from pathlib import Path
import sys
import unittest

import audit_svzerod_rcr_network as checker

TRACE=None


class AuditTests(unittest.TestCase):
    def test_observed_windows_and_mutations(self):
        original=checker.read_windows(TRACE)
        self.assertTrue(all(checker.audit(original)['checks'].values()))
        changes=[(0,'time_end','0.001','time'),(0,'pc_end','0.5','rcr_exact'),
                 (0,'port_flow_end','1e-6','interface_flow'),(0,'network_volume_out','1e-10','interface_volume'),
                 (0,'network_volume_end','1e-9','network_balance'),(1,'q_start','1e-6','continuity'),
                 (0,'reported_flow_error','1e-6','reported_residuals'),(0,'iterations','100','work_bounds')]
        for index,key,change,gate in changes:
            windows=copy.deepcopy(original);windows[index][key]+=Decimal(change)
            with self.subTest(key=key,gate=gate):self.assertFalse(checker.audit(windows)['checks'][gate])
        windows=copy.deepcopy(original);windows[0]['pc_end']=Decimal('NaN')
        with self.assertRaises(ValueError):checker.audit(windows)
        with self.assertRaises(ValueError):checker.audit(original[:1])


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('trace',type=Path);args=p.parse_args();TRACE=args.trace
    unittest.main(argv=[sys.argv[0]])
