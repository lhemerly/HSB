#!/usr/bin/env python3
"""Mutation tests for the synthetic Heart CFL sensitivity audit."""
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if len(sys.argv)!=15:raise SystemExit('usage: test_audit_svoned_pulse_heart_cfl.py N100 N200 N400 H100_05 H200_05 H400_05 H100_025 H200_025 H400_025 H100_0125 H200_0125 H400_0125 PRIOR_SPACE PRIOR400')
ORIGINAL=list(map(lambda x:Path(x).resolve(),sys.argv[1:]));SCRIPT=Path(__file__).with_name('audit_svoned_pulse_heart_cfl.py').resolve()
class CflAuditTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name);self.natives=[];self.hearts=[]
        for i,src in enumerate(ORIGINAL[:3]):
            d=self.root/f'n{i}';d.mkdir();self.natives.append(d)
            for name in ('oned.log','results_pulse_seg0_pressure.dat','results_pulse_seg0_flow.dat','results_pulse_seg0_area.dat'):shutil.copyfile(src/name,d/name)
        for i,src in enumerate(ORIGINAL[3:12]):
            h=self.root/f'h{i}.json';shutil.copyfile(src,h);self.hearts.append(h)
        self.prior=[]
        for i,src in enumerate(ORIGINAL[12:14]):
            q=self.root/f'p{i}.json';shutil.copyfile(src,q);self.prior.append(q)
        self.out=self.root/'out.json'
    def audit(self):return subprocess.run([sys.executable,str(SCRIPT),*map(str,self.natives),*map(str,self.hearts),*map(str,self.prior),str(self.out)],capture_output=True,text=True)
    def test_baseline_keeps_failed_gates(self):
        r=self.audit();self.assertEqual(r.returncode,1,r.stderr);d=json.loads(self.out.read_text());self.assertEqual(set(k for k,v in d['checks'].items() if not v),{'space-100-200-pressure','space-200-400-pressure','time-100-0.5-0.25-pressure'})
    def test_bad_cfl_label_rejected(self):
        p=self.hearts[3];d=json.loads(p.read_text());d['cfl_limit']=.125;p.write_text(json.dumps(d));self.assertNotEqual(self.audit().returncode,0);self.assertFalse(self.out.exists())
    def test_pressure_corruption_fails_comparison(self):
        p=self.hearts[7];d=json.loads(p.read_text());d['samples'][10]['cells'][0]['pressure_pa']+=100.;p.write_text(json.dumps(d));r=self.audit();self.assertEqual(r.returncode,1);d=json.loads(self.out.read_text());self.assertFalse(d['checks']['pulse-200-0.125-pressure_profile']);self.assertFalse(d['checks']['time-200-0.25-0.125-pressure'])
    def test_missing_native_data_rejected(self):
        (self.natives[2]/'results_pulse_seg0_flow.dat').unlink();self.assertNotEqual(self.audit().returncode,0);self.assertFalse(self.out.exists())
if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
