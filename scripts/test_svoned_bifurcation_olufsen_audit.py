#!/usr/bin/env python3
"""Integrity and failure-retention tests for the bifurcation audits."""
import json,shutil,subprocess,sys,tempfile,unittest
from pathlib import Path
if len(sys.argv)!=8:raise SystemExit('usage: test_svoned_bifurcation_olufsen_audit.py INPUT NATIVE AUDIT H20 H40 H80 H80_COARSE')
ORIGINAL=[Path(x).resolve() for x in sys.argv[1:]];HERE=Path(__file__).resolve().parent
class BifurcationTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name);self.args=ORIGINAL.copy();self.out=self.root/'report.json'
    def run_audit(self):return subprocess.run([sys.executable,str(HERE/'audit_svoned_bifurcation_olufsen.py'),*map(str,self.args[:7]),str(self.out)],capture_output=True,text=True,timeout=90)
    def replace_json(self,index):
        data=json.loads(self.args[index].read_text());p=self.root/f'{index}.json';self.args[index]=p;return data,p
    def test_passed_baseline(self):
        r=self.run_audit();self.assertEqual(r.returncode,0,r.stderr);self.assertEqual(json.loads(self.out.read_text())['status'],'passed')
    def test_missing_upstream_check_rejected(self):
        d,p=self.replace_json(2);d['checks'].pop('pressure-0-0-mean');p.write_text(json.dumps(d));r=self.run_audit();self.assertNotEqual(r.returncode,0);self.assertIn('recomputation mismatch',r.stderr);self.assertFalse(self.out.exists())
    def test_modified_native_bytes_rejected(self):
        p=self.root/'native';shutil.copytree(self.args[1],p);q=p/'results_bifurcation_RCR_seg0_pressure.dat';q.write_bytes(q.read_bytes()+b' ');self.args[1]=p;r=self.run_audit();self.assertNotEqual(r.returncode,0);self.assertFalse(self.out.exists())
    def test_wrong_method_rejected(self):
        d,p=self.replace_json(5);d['method']='maccormack';p.write_text(json.dumps(d));r=self.run_audit();self.assertNotEqual(r.returncode,0);self.assertFalse(self.out.exists())
    def test_perturbed_pressure_fails_scientific_gate(self):
        d,p=self.replace_json(5);d['samples'][132]['segments'][1]['end']['pressure_pa']+=2500;p.write_text(json.dumps(d));r=self.run_audit();self.assertEqual(r.returncode,1,r.stderr);self.assertEqual(json.loads(self.out.read_text())['status'],'failed')
    def test_wrong_wall_law_rejected(self):
        d,p=self.replace_json(5);d['wall_law']='square';p.write_text(json.dumps(d));r=self.run_audit();self.assertNotEqual(r.returncode,0);self.assertFalse(self.out.exists())
    def test_pressure_improvement_gate_is_enforced(self):
        d,p=self.replace_json(5);cells=d['samples'][132]['segments'][0]['cells'];cells[7]['pressure_pa']+=1000;cells[8]['pressure_pa']+=1000;p.write_text(json.dumps(d));r=self.run_audit();self.assertEqual(r.returncode,1,r.stderr);self.assertFalse(json.loads(self.out.read_text())['checks']['pressure-improvement'])
if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
