#!/usr/bin/env python3
"""Mutation tests for full-profile synthetic linear reference and comparison."""
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if len(sys.argv)!=10:raise SystemExit('usage: test_svoned_pulse_linear_cells.py REF AUDIT N100 N200 N400 H100 H200 H400 PRIOR_CFL_AUDIT')
ORIGINAL=[Path(x).resolve() for x in sys.argv[1:]];HERE=Path(__file__).resolve().parent
class FullReferenceTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name);self.ref=self.root/'ref.json';self.ind=self.root/'ind.json';self.prior=self.root/'prior.json';self.heart=[]
        shutil.copyfile(ORIGINAL[0],self.ref);shutil.copyfile(ORIGINAL[1],self.ind);shutil.copyfile(ORIGINAL[8],self.prior)
        for i,src in enumerate(ORIGINAL[5:8]):
            p=self.root/f'h{i}.json';shutil.copyfile(src,p);self.heart.append(p)
        self.native=ORIGINAL[2:5];self.out=self.root/'out.json'
    def compare(self):return subprocess.run([sys.executable,str(HERE/'compare_svoned_pulse_linear_cells.py'),str(self.ref),str(self.ind),*map(str,self.native),*map(str,self.heart),str(self.prior),str(self.out)],capture_output=True,text=True,timeout=60)
    def test_reference_accuracy_passes_but_original_sensitivity_fails(self):
        r=self.compare();self.assertEqual(r.returncode,1,r.stderr);d=json.loads(self.out.read_text());self.assertEqual(d['reference_accuracy_status'],'passed');self.assertEqual(set(k for k,v in d['checks'].items() if not v),{'original-sensitivity-100-200-pressure','original-sensitivity-200-400-pressure'})
    def test_altered_reference_rejected_by_hash_binding(self):
        d=json.loads(self.ref.read_text());d['rows']['deepest'][10][0]+=.1;self.ref.write_text(json.dumps(d));self.assertNotEqual(self.compare().returncode,0);self.assertFalse(self.out.exists())
    def test_unqualified_audit_rejected(self):
        d=json.loads(self.ind.read_text());d['status']='failed';self.ind.write_text(json.dumps(d));self.assertNotEqual(self.compare().returncode,0);self.assertFalse(self.out.exists())
    def test_duplicate_audit_case_rejected(self):
        d=json.loads(self.ind.read_text());d['cases'][1]=d['cases'][0];self.ind.write_text(json.dumps(d));r=self.compare();self.assertNotEqual(r.returncode,0);self.assertIn('case coverage mismatch',r.stderr);self.assertFalse(self.out.exists())
    def test_altered_prior_and_heart_are_rejected(self):
        self.prior.write_bytes(self.prior.read_bytes()+b' ');self.assertNotEqual(self.compare().returncode,0);self.assertFalse(self.out.exists());shutil.copyfile(ORIGINAL[8],self.prior)
        self.heart[1].write_bytes(self.heart[1].read_bytes()+b' ');self.assertNotEqual(self.compare().returncode,0);self.assertFalse(self.out.exists())
    def test_scalar_audit_detects_altered_selected_cell(self):
        d=json.loads(self.ref.read_text());d['rows']['deepest'][10][0]+=.1;self.ref.write_text(json.dumps(d));r=subprocess.run([sys.executable,str(HERE/'audit_svoned_pulse_linear_cells.py'),str(self.ref),str(self.out)],capture_output=True,text=True,timeout=90);self.assertEqual(r.returncode,1,r.stderr);self.assertEqual(json.loads(self.out.read_text())['status'],'failed')
    def test_scalar_audit_rejects_unqualified_reference(self):
        d=json.loads(self.ref.read_text());d['status']='failed';self.ref.write_text(json.dumps(d));r=subprocess.run([sys.executable,str(HERE/'audit_svoned_pulse_linear_cells.py'),str(self.ref),str(self.out)],capture_output=True,text=True,timeout=30);self.assertNotEqual(r.returncode,0);self.assertFalse(self.out.exists())
if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
