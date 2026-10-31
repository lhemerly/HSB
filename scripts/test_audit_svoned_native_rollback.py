#!/usr/bin/env python3
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
import audit_svoned_native_rollback as audit

DIRECTORY=Path(sys.argv[1])

class RollbackAuditTests(unittest.TestCase):
    def test_observed_failures_and_corruption(self):
        r=audit.audit(DIRECTORY)
        self.assertFalse(r['rcr-two']['comparisons']['same']['passes'])
        self.assertFalse(r['rcr-two']['comparisons']['perturbed']['passes'])
        self.assertEqual(r['one-substep']['nonconvergence_counts']['baseline'],2)
        self.assertFalse(r['one-substep']['comparisons']['same']['passes'])
        self.assertTrue(r['resistance']['comparisons']['same']['passes'])
        with tempfile.TemporaryDirectory() as temp:
            d=Path(temp)
            for c in audit.CONFIGS:
                for a in audit.ARMS:
                    name=f'svoned-native-readback-{c}-{a}-v1.log'
                    shutil.copyfile(DIRECTORY/name,d/name)
            path=d/'svoned-native-readback-resistance-same-v1.log'
            lines=path.read_text().splitlines();idx=next(i for i,s in enumerate(lines) if 'SVONED_PROBE ' in s)
            result=json.loads(lines[idx].split('SVONED_PROBE ',1)[1]);result['reset_error']=1e-5
            lines[idx]='SVONED_PROBE '+json.dumps(result);path.write_text('\n'.join(lines))
            with self.assertRaises(ValueError):audit.audit(d)
            path.write_text((DIRECTORY/path.name).read_text()+'\nError: Newton not converged\n')
            self.assertFalse(audit.audit(d)['resistance']['comparisons']['same']['passes'])
            path.unlink()
            with self.assertRaises(FileNotFoundError):audit.audit(d)

if __name__=='__main__':unittest.main(argv=[sys.argv[0]])
