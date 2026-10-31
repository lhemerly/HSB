#!/usr/bin/env python3
"""Mutation checks for the informed 800-cell synthetic pulse audit."""
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if len(sys.argv)!=10:raise SystemExit('usage: test_svoned_pulse_800.py REF AUDIT N400_12800 N400_25600 N800_12800 N800_25600 H400_00625 H800_0125 H800_00625')
ORIGINAL=[Path(x).resolve() for x in sys.argv[1:]];HERE=Path(__file__).resolve().parent
class Pulse800Tests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);root=Path(self.tmp.name);self.ref=root/'ref.json';self.ind=root/'ind.json';self.hearts=[];self.out=root/'out.json'
        shutil.copyfile(ORIGINAL[0],self.ref);shutil.copyfile(ORIGINAL[1],self.ind)
        for i,src in enumerate(ORIGINAL[6:9]):
            h=root/f'h{i}.json';shutil.copyfile(src,h);self.hearts.append(h)
        self.native=ORIGINAL[2:6]
    def audit(self):return subprocess.run([sys.executable,str(HERE/'audit_svoned_pulse_800.py'),str(self.ref),str(self.ind),*map(str,self.native),*map(str,self.hearts),str(self.out)],capture_output=True,text=True,timeout=90)
    def test_retains_prior_pressure_failures(self):
        r=self.audit();self.assertEqual(r.returncode,1,r.stderr);d=json.loads(self.out.read_text());self.assertEqual(d['status'],'failed');self.assertFalse(d['prior_sensitivity_checks']['original-sensitivity-100-200-pressure']);self.assertFalse(d['prior_sensitivity_checks']['original-sensitivity-200-400-pressure'])
    def test_altered_reference_hash_rejected(self):
        d=json.loads(self.ref.read_text());d['rows']['deepest'][3][0]+=.1;self.ref.write_text(json.dumps(d));self.assertNotEqual(self.audit().returncode,0);self.assertFalse(self.out.exists())
    def test_duplicate_audit_cases_rejected(self):
        d=json.loads(self.ind.read_text());d['cases'][1]=d['cases'][0];self.ind.write_text(json.dumps(d));r=self.audit();self.assertNotEqual(r.returncode,0);self.assertIn('coverage mismatch',r.stderr);self.assertFalse(self.out.exists())
    def test_wrong_heart_label_rejected(self):
        d=json.loads(self.hearts[2].read_text());d['cfl_limit']=.125;self.hearts[2].write_text(json.dumps(d));self.assertNotEqual(self.audit().returncode,0);self.assertFalse(self.out.exists())
    def test_prior_heart_bytes_are_bound(self):
        self.hearts[0].write_bytes(self.hearts[0].read_bytes()+b' ');self.assertNotEqual(self.audit().returncode,0);self.assertFalse(self.out.exists())
if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
