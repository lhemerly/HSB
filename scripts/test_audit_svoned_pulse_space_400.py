#!/usr/bin/env python3
"""Mutation checks for the 400-cell synthetic pulse follow-up."""
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if len(sys.argv)!=8:raise SystemExit('usage: test_audit_svoned_pulse_space_400.py N200_12800 N200_25600 N400_12800 N400_25600 H200 H400 PRIOR_AUDIT')
ORIGINAL=list(map(lambda x:Path(x).resolve(),sys.argv[1:]));SCRIPT=Path(__file__).with_name('audit_svoned_pulse_space_400.py').resolve()
class FollowUpTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name);self.native=[]
        for i,src in enumerate(ORIGINAL[:4]):
            d=self.root/f'n{i}';d.mkdir();self.native.append(d)
            for name in ('oned.log','results_pulse_seg0_pressure.dat','results_pulse_seg0_flow.dat','results_pulse_seg0_area.dat'):shutil.copyfile(src/name,d/name)
        self.heart=[]
        for i,src in enumerate(ORIGINAL[4:6]):
            h=self.root/f'h{i}.json';shutil.copyfile(src,h);self.heart.append(h)
        self.prior=self.root/'prior.json';shutil.copyfile(ORIGINAL[6],self.prior);self.out=self.root/'out.json'
    def audit(self):return subprocess.run([sys.executable,str(SCRIPT),*map(str,self.native),*map(str,self.heart),str(self.prior),str(self.out)],capture_output=True,text=True)
    def test_known_pressure_gate(self):
        r=self.audit();self.assertEqual(r.returncode,1,r.stderr);d=json.loads(self.out.read_text());self.assertEqual([k for k,v in d['checks'].items() if not v],['heart-pressure'])
    def test_corrupt_heart_pressure_fails_profile(self):
        p=self.heart[1];d=json.loads(p.read_text());d['samples'][10]['cells'][0]['pressure_pa']+=100.;p.write_text(json.dumps(d));r=self.audit();self.assertEqual(r.returncode,1);d=json.loads(self.out.read_text());self.assertFalse(d['checks']['pulse-400-25600-pressure_profile'])
    def test_missing_native_field_rejected(self):
        (self.native[3]/'results_pulse_seg0_flow.dat').unlink();self.assertNotEqual(self.audit().returncode,0);self.assertFalse(self.out.exists())

if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
