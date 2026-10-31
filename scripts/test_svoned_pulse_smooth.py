#!/usr/bin/env python3
"""Integrity checks for the smooth-inlet comparison and its failure retention."""
import json,shutil,subprocess,sys,tempfile,unittest
from pathlib import Path
if len(sys.argv)!=8:raise SystemExit('usage: test_svoned_pulse_smooth.py REF AUDIT H100 H200 H400 H800 H800_COARSE')
ORIGINAL=[Path(x).resolve() for x in sys.argv[1:]];HERE=Path(__file__).resolve().parent
class SmoothTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.files=[]
        for i,p in enumerate(ORIGINAL):
            d=Path(self.tmp.name)/f'{i}.json';shutil.copyfile(p,d);self.files.append(d)
        self.out=Path(self.tmp.name)/'out.json'
    def run_audit(self):return subprocess.run([sys.executable,str(HERE/'audit_svoned_pulse_smooth.py'),*map(str,self.files),str(self.out)],capture_output=True,text=True,timeout=90)
    def test_preserves_triangle_failures(self):
        r=self.run_audit();self.assertEqual(r.returncode,1,r.stderr);d=json.loads(self.out.read_text());self.assertEqual(d['status'],'failed');self.assertFalse(d['prior_triangle_checks']['original-sensitivity-100-200-pressure']);self.assertFalse(d['prior_triangle_checks']['original-sensitivity-200-400-pressure']);self.assertFalse(d['prior_triangle_checks']['original-sensitivity-400-800-pressure'])
    def test_changed_reference_rejected(self):
        d=json.loads(self.files[0].read_text());d['rows']['deepest'][0][0]+=.1;self.files[0].write_text(json.dumps(d));self.assertNotEqual(self.run_audit().returncode,0);self.assertFalse(self.out.exists())
    def test_duplicated_independent_case_rejected(self):
        d=json.loads(self.files[1].read_text());d['cases'][1]=d['cases'][0];self.files[1].write_text(json.dumps(d));r=self.run_audit();self.assertNotEqual(r.returncode,0);self.assertIn('coverage mismatch',r.stderr);self.assertFalse(self.out.exists())
    def test_wrong_waveform_rejected(self):
        d=json.loads(self.files[5].read_text());d['waveform']='triangle';self.files[5].write_text(json.dumps(d));self.assertNotEqual(self.run_audit().returncode,0);self.assertFalse(self.out.exists())
    def test_wrong_cfl_rejected(self):
        d=json.loads(self.files[6].read_text());d['cfl_limit']=.0625;self.files[6].write_text(json.dumps(d));self.assertNotEqual(self.run_audit().returncode,0);self.assertFalse(self.out.exists())
if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
