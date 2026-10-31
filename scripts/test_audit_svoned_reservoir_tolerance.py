#!/usr/bin/env python3
from pathlib import Path
import sys
import tempfile
import unittest
import audit_svoned_reservoir_tolerance as audit

BASE,TIGHT,DIAG=map(Path,sys.argv[1:4])

class ToleranceAuditTests(unittest.TestCase):
    def test_retains_partial_failure(self):
        r=audit.audit(BASE,TIGHT,DIAG)
        self.assertEqual(r['status'],'incomplete')
        self.assertEqual(r['accepted_windows'],1)
        self.assertGreater(r['best_absolute_residual_cm3_s'],1e-8)
        self.assertIsNone(r['differences'])
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'diagnostic.log'
            lines=DIAG.read_text().splitlines()
            first=next(i for i,l in enumerate(lines) if 'TOLERANCE_TRIAL ' in l)
            path.write_text('\n'.join(lines[:first]+lines[first+1:]))
            with self.assertRaises(ValueError):audit.audit(BASE,TIGHT,path)

if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
