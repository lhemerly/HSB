#!/usr/bin/env python3
import copy
from decimal import Decimal
from pathlib import Path
import sys
import tempfile
import unittest
import audit_svoned_reservoir_temporal as audit

DIRECTORY=Path(sys.argv[1])

class TemporalAuditTests(unittest.TestCase):
    def test_observed_and_mutations(self):
        groups={}
        for count in audit.COUNTS:
            w,result=audit.read(DIRECTORY/f'svoned-reservoir-temporal-{count}-v1.log',count)
            self.assertTrue(all(result['checks'].values()))
            groups[count]=audit.samples(w,count)
        self.assertTrue(all(x['passes'] for x in audit.compare(groups).values()))
        altered=copy.deepcopy(groups)
        altered[400][0]['inlet_flow']+=Decimal('1')
        self.assertFalse(audit.compare(altered)['inlet_flow']['passes'])
        with tempfile.TemporaryDirectory() as tmp:
            source=DIRECTORY/'svoned-reservoir-temporal-100-v1.log';p=Path(tmp)/'trace.log'
            lines=source.read_text().splitlines();p.write_text('\n'.join(lines[:-1]))
            with self.assertRaises(ValueError):audit.read(p,100)
            p.write_text(source.read_text())
            with self.assertRaises(ValueError):audit.read(p,200)

if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
