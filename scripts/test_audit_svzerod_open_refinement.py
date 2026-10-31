#!/usr/bin/env python3
import copy
from decimal import Decimal as D
from pathlib import Path
import sys
import tempfile
import unittest
import audit_svzerod_open_refinement as study

LOGS=Path(sys.argv[1])

class RefinementAuditTests(unittest.TestCase):
    def test_sample_authentication_and_completeness(self):
        original=(LOGS/'svzerod-open-refinement-t800-v1.log').read_text()
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'trace.log'
            def check(text):
                path.write_text(text)
                return study.read(path,'t800')
            samples,_=check(original)
            self.assertEqual(len(samples),80)
            lines=original.splitlines()
            sample=next(i for i,line in enumerate(lines) if 'REFINE_SAMPLE ' in line)
            missing=lines[:sample]+lines[sample+1:]
            with self.assertRaises(ValueError):check('\n'.join(missing))
            changed=copy.copy(lines)
            changed[sample]=changed[sample].replace('"index":1', '"index":2',1)
            with self.assertRaises(ValueError):check('\n'.join(changed))
            with self.assertRaises(ValueError):study.read(path,'x20')

    def test_refinement_comparison_gates(self):
        def samples(value):return [{'flow':D(value),'capacitor_pressure':D(value),'vessel_volume':D(value)}]*80
        data={name:samples('0') for name in study.CONFIGS}
        for name in ('t800','x20'):data[name]=samples('0.0000001')
        for name in ('t1600','x40'):data[name]=samples('0.00000001')
        result=study.compare(data)
        self.assertTrue(all(v['passes'] for arm in result.values() for v in arm.values()))
        data['t3200']=samples('0.0000003')
        self.assertFalse(study.compare(data)['time']['flow']['passes'])

if __name__=='__main__':unittest.main(argv=[sys.argv[0]])
