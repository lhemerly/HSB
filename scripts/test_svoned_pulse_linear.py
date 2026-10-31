#!/usr/bin/env python3
"""Mutation checks for the synthetic linear reference and solver comparison."""
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if len(sys.argv)!=5:raise SystemExit('usage: test_svoned_pulse_linear.py DEEP_REFERENCE DEEP_AUDIT NATIVE_DIR HEART_JSON')
REF,AUDIT,NATIVE,HEART=(Path(x).resolve() for x in sys.argv[1:]);HERE=Path(__file__).resolve().parent
class LinearReferenceTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name)
        self.ref=self.root/'reference.json';self.audit=self.root/'audit.json';self.heart=self.root/'heart.json'
        for source,target in ((REF,self.ref),(AUDIT,self.audit),(HEART,self.heart)):shutil.copyfile(source,target)
        self.native=NATIVE;self.out=self.root/'out.json'
    def compare(self,setting='deep'):
        return subprocess.run([sys.executable,str(HERE/'compare_svoned_pulse_linear.py'),str(self.ref),str(self.audit),str(self.native),str(self.heart),str(self.out),setting],capture_output=True,text=True)
    def test_valid_comparison(self):
        r=self.compare();self.assertEqual(r.returncode,0,r.stderr);self.assertEqual(json.loads(self.out.read_text())['status'],'passed')
    def test_reference_hash_mismatch_rejected(self):
        d=json.loads(self.ref.read_text());d['reference_rows']['deep'][3][0]+=.1;self.ref.write_text(json.dumps(d));r=self.compare();self.assertNotEqual(r.returncode,0);self.assertFalse(self.out.exists())
    def test_failed_audit_and_wrong_setting_rejected(self):
        d=json.loads(self.audit.read_text());d['status']='failed';self.audit.write_text(json.dumps(d));self.assertNotEqual(self.compare().returncode,0);self.assertFalse(self.out.exists())
        shutil.copyfile(AUDIT,self.audit);self.assertNotEqual(self.compare('finer').returncode,0);self.assertFalse(self.out.exists())
    def test_bad_heart_label_rejected(self):
        d=json.loads(self.heart.read_text());d['cfl_limit']=.125;self.heart.write_text(json.dumps(d));self.assertNotEqual(self.compare().returncode,0);self.assertFalse(self.out.exists())
    def test_independent_audit_rejects_altered_reference(self):
        d=json.loads(self.ref.read_text());d['reference_rows']['deep'][3][0]+=.1;self.ref.write_text(json.dumps(d));r=subprocess.run([sys.executable,str(HERE/'audit_svoned_pulse_linear_reference.py'),str(self.ref),str(self.out),'deep'],capture_output=True,text=True);self.assertEqual(r.returncode,1);self.assertEqual(json.loads(self.out.read_text())['status'],'failed')
    def test_unqualified_reference_rejected(self):
        d=json.loads(self.ref.read_text());d['status']='failed';self.ref.write_text(json.dumps(d));r=subprocess.run([sys.executable,str(HERE/'audit_svoned_pulse_linear_reference.py'),str(self.ref),str(self.out),'deep'],capture_output=True,text=True);self.assertNotEqual(r.returncode,0);self.assertFalse(self.out.exists())
if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
