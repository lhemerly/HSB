#!/usr/bin/env python3
import argparse
import copy
from decimal import Decimal
from pathlib import Path
import sys
import unittest
import audit_svzerod_multiport_pulse as checker

TRACE=None


class PulseAuditTests(unittest.TestCase):
    def test_observed_and_mutations(self):
        original,summary=checker.read_trace(TRACE)
        self.assertTrue(all(checker.audit(original,summary)['checks'].values()))
        mutations=[('time_end','0.01','time'),('q_mid','0.0001','exchange'),
                   ('pc_end','10','rcr_exact'),('port_flow_end','0.0001','endpoint_flow'),
                   ('network_volume_end','0.000001','network_balance'),
                   ('aggregate_volume_in','0.000001','port_sum'),('iterations','40','work')]
        for key,value,gate in mutations:
            rows=copy.deepcopy(original);rows[0][key]+=Decimal(value)
            with self.subTest(key=key):self.assertFalse(checker.audit(rows,summary)['checks'][gate])
        rows=copy.deepcopy(original);rows[0]['q_mid']=Decimal('NaN')
        with self.assertRaises(ValueError):checker.audit(rows,summary)
        with self.assertRaises(ValueError):checker.audit(original[:-1],summary)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('trace',type=Path);args=p.parse_args();TRACE=args.trace
    unittest.main(argv=[sys.argv[0]])
