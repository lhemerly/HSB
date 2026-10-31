#!/usr/bin/env python3
import argparse
import copy
from decimal import Decimal
from pathlib import Path
import sys
import unittest
import audit_svzerod_rcr_refinement as checker

TRACE=None


class RefinementAuditTests(unittest.TestCase):
    def test_observed_and_mutations(self):
        record=checker.read_record(TRACE);self.assertTrue(all(checker.audit(record)['checks'].values()))
        for index,key,change,gate in [(2,'time','0.001','time'),(2,'capacitor_pressure','1000','thresholds')]:
            item=copy.deepcopy(record);item['runs'][index][key]+=Decimal(change)
            with self.subTest(key=key):self.assertFalse(checker.audit(item)['checks'][gate])
        item=copy.deepcopy(record);item['runs'][2]['windows'][0]['flow_error']=Decimal('1e-4')
        self.assertFalse(checker.audit(item)['checks']['window_gates'])
        item=copy.deepcopy(record);item['runs'][2]['areas'][0]=Decimal('NaN')
        with self.assertRaises(ValueError):checker.audit(item)
        item=copy.deepcopy(record);item['runs'][2]['flows'].pop()
        with self.assertRaises(ValueError):checker.audit(item)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('trace',type=Path);args=p.parse_args();TRACE=args.trace
    unittest.main(argv=[sys.argv[0]])
