#!/usr/bin/env python3
from pathlib import Path
import re
import sys
import tempfile
import unittest
import audit_svoned_native_tolerance as checker

BASE,CONTROL,OLD,REPLAY,PROTOCOL,NATIVE=map(Path,sys.argv[1:7])

class NativeToleranceAuditTests(unittest.TestCase):
    def test_control_and_mutations(self):
        good=checker.audit(BASE,CONTROL,OLD,REPLAY,PROTOCOL,NATIVE)
        self.assertTrue(all(good['checks'].values()));self.assertEqual(good['native_substeps'],64)
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'protocol';lines=PROTOCOL.read_text().splitlines()
            index=next(i for i,l in enumerate(lines) if l.startswith('STATE '))
            parts=lines[index].split();parts[4]=str(float(parts[4])+1.);lines[index]=' '.join(parts);p.write_text('\n'.join(lines))
            self.assertFalse(checker.audit(BASE,CONTROL,OLD,REPLAY,p,NATIVE)['checks']['state_exact'])
            n=Path(tmp)/'native.log';s=NATIVE.read_text();matches=list(re.finditer(r'iter: (\d+) normf: ([\d.eE+-]+) norms: ([\d.eE+-]+)',s));last=matches[-1]
            n.write_text(s[:last.start(2)]+'1e-3'+s[last.end(2):])
            self.assertFalse(checker.audit(BASE,CONTROL,OLD,REPLAY,PROTOCOL,n)['checks']['all_recorded_native_residuals_below_threshold'])
            n.write_text(s+'\nNewton not converged\n')
            with self.assertRaises(ValueError):checker.audit(BASE,CONTROL,OLD,REPLAY,PROTOCOL,n)

if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
