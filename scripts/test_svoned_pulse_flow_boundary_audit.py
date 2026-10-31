#!/usr/bin/env python3
"""Audit integrity tests for the synthetic prescribed-flow experiment."""
import copy,json,shutil,subprocess,sys,tempfile,unittest
from pathlib import Path
if len(sys.argv)!=2:raise SystemExit('usage: test_svoned_pulse_flow_boundary_audit.py MANIFEST')
ORIGINAL=json.loads(Path(sys.argv[1]).read_text());HERE=Path(__file__).resolve().parent
for value in ORIGINAL['references'].values():
    for key in value:value[key]=str(Path(value[key]).resolve())
for key in ORIGINAL['native']:ORIGINAL['native'][key]=str(Path(ORIGINAL['native'][key]).resolve())
for value in ORIGINAL['heart'].values():
    for key in value:value[key]=str(Path(value[key]).resolve())
class AuditTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name);self.data=copy.deepcopy(ORIGINAL);self.manifest=self.root/'manifest.json';self.out=self.root/'out.json'
    def run_audit(self):
        self.manifest.write_text(json.dumps(self.data));return subprocess.run([sys.executable,str(HERE/'audit_svoned_pulse_flow_boundary.py'),str(self.manifest),str(self.out)],capture_output=True,text=True,timeout=90)
    def test_preserves_original_and_new_pressure_failures(self):
        r=self.run_audit();self.assertEqual(r.returncode,1,r.stderr);d=json.loads(self.out.read_text());self.assertEqual(d['status'],'failed');self.assertFalse(d['original_triangle_checks']['original-sensitivity-100-200-pressure']);self.assertFalse(d['original_triangle_checks']['original-sensitivity-400-800-pressure']);self.assertFalse(d['checks']['triangle-mesh-400-800-pressure'])
    def test_wrong_configuration_rejected(self):
        p=Path(self.data['heart']['smooth']['800']);d=json.loads(p.read_text());d['flow_boundary']='legacy';q=self.root/'heart.json';q.write_text(json.dumps(d));self.data['heart']['smooth']['800']=str(q);self.assertNotEqual(self.run_audit().returncode,0);self.assertFalse(self.out.exists())
    def test_modified_reference_rejected(self):
        p=Path(self.data['references']['smooth']['reference']);q=self.root/p.name;shutil.copyfile(p,q);q.write_bytes(q.read_bytes()+b' ');self.data['references']['smooth']['reference']=str(q);self.assertNotEqual(self.run_audit().returncode,0);self.assertFalse(self.out.exists())
    def test_modified_native_rejected(self):
        p=Path(self.data['native']['800']);q=self.root/p.name;shutil.copytree(p,q);z=q/'results_pulse_seg0_pressure.dat';z.write_bytes(z.read_bytes()+b' ');self.data['native']['800']=str(q);self.assertNotEqual(self.run_audit().returncode,0);self.assertFalse(self.out.exists())
if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
