#!/usr/bin/env python3
"""Mutation checks for the synthetic pulse space/time auditor."""
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if len(sys.argv)!=10:
    raise SystemExit('usage: test_audit_svoned_pulse_space.py N50_12800 N50_25600 N100_12800 N100_25600 N200_12800 N200_25600 H50 H100 H200')
ORIGINALS=list(map(lambda x:Path(x).resolve(),sys.argv[1:]));AUDITOR=Path(__file__).with_name('audit_svoned_pulse_space.py').resolve()

class SpaceAuditTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);root=Path(self.tmp.name);self.native=[]
        for i,source in enumerate(ORIGINALS[:6]):
            d=root/f'n{i}';d.mkdir();self.native.append(d)
            for name in ('oned.log','results_pulse_seg0_pressure.dat','results_pulse_seg0_flow.dat','results_pulse_seg0_area.dat'):shutil.copyfile(source/name,d/name)
        self.heart=[]
        for i,source in enumerate(ORIGINALS[6:]):
            h=root/f'h{i}.json';shutil.copyfile(source,h);self.heart.append(h)
        self.out=root/'report.json'
    def run_audit(self):
        return subprocess.run([sys.executable,str(AUDITOR),*map(str,self.native),*map(str,self.heart),str(self.out)],capture_output=True,text=True)
    def test_baseline_preserves_failed_heart_gate(self):
        r=self.run_audit();self.assertEqual(r.returncode,1,r.stderr);d=json.loads(self.out.read_text())
        self.assertEqual([k for k,v in d['checks'].items() if not v],['heart-spatial-fine-pressure'])
    def test_corrupt_native_pressure_is_rejected(self):
        p=self.native[5]/'results_pulse_seg0_pressure.dat';rows=[x.split() for x in p.read_text().splitlines()];rows[20][10]='100000';p.write_text('\n'.join(' '.join(row) for row in rows)+'\n')
        r=self.run_audit();self.assertEqual(r.returncode,1);d=json.loads(self.out.read_text());self.assertFalse(d['checks']['native-spatial-fine-pressure']);self.assertFalse(d['checks']['pulse-200-25600-pressure_profile'])
    def test_truncated_native_field_is_rejected(self):
        p=self.native[1]/'results_pulse_seg0_area.dat';p.write_text('\n'.join(p.read_text().splitlines()[:-1])+'\n');self.assertNotEqual(self.run_audit().returncode,0);self.assertFalse(self.out.exists())
    def test_bad_heart_time_is_rejected(self):
        p=self.heart[1];data=json.loads(p.read_text());data['samples'][5]['time_s']+=.01;p.write_text(json.dumps(data));self.assertNotEqual(self.run_audit().returncode,0);self.assertFalse(self.out.exists())

if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
