#!/usr/bin/env python3
"""Integrity and failure-retention checks for Heart 160-cell study."""
import json,re,shutil,subprocess,sys,tempfile,unittest
from pathlib import Path
if len(sys.argv)!=8:raise SystemExit('usage: test_svoned_bifurcation_heart160.py INPUT NATIVE_DEEP DEEP_AUDIT H40 H80 H160 H80_COARSE')
ORIGINAL=[Path(x).resolve() for x in sys.argv[1:]];HERE=Path(__file__).resolve().parent
class Heart160Tests(unittest.TestCase):
    def setUp(self):self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name);self.args=ORIGINAL.copy();self.out=self.root/'out.json'
    def audit(self):return subprocess.run([sys.executable,str(HERE/'audit_svoned_bifurcation_heart160.py'),*map(str,self.args),str(self.out)],capture_output=True,text=True,timeout=120)
    def mutate_json(self,index):
        d=json.loads(self.args[index].read_text());p=self.root/f'{index}.json';self.args[index]=p;return d,p
    def test_retains_prior_failure(self):
        r=self.audit();self.assertEqual(r.returncode,1,r.stderr);d=json.loads(self.out.read_text());self.assertEqual(d['status'],'failed');self.assertEqual(d['heart_status'],'passed')
    def test_altered_retained_heart_rejected(self):
        p=self.root/'h80.json';shutil.copyfile(self.args[4],p);p.write_bytes(p.read_bytes()+b' ');self.args[4]=p;r=self.audit();self.assertNotEqual(r.returncode,0);self.assertFalse(self.out.exists())
    def test_unqualified_native_audit_rejected(self):
        d,p=self.mutate_json(2);d['deep_status']='failed';p.write_text(json.dumps(d));r=self.audit();self.assertNotEqual(r.returncode,0);self.assertFalse(self.out.exists())
    def test_bad_heart_balance_withholds_comparison(self):
        d,p=self.mutate_json(5);d['sum_absolute_volume_balance_m3']=1e-9;p.write_text(json.dumps(d));r=self.audit();self.assertEqual(r.returncode,1,r.stderr);x=json.loads(self.out.read_text());self.assertEqual(x['heart_status'],'withheld');self.assertNotIn('heart_native',x)
    def test_wrong_law_rejected(self):
        d,p=self.mutate_json(5);d['wall_law']='square';p.write_text(json.dumps(d));r=self.audit();self.assertNotEqual(r.returncode,0);self.assertFalse(self.out.exists())
    def test_duplicate_native_time_rejected(self):
        p=self.root/'native';shutil.copytree(self.args[1],p);q=p/'oned.log';s=q.read_text();a,b=list(re.finditer(r'Time\s*=\s*([0-9.eE+-]+)',s))[:2];s=s[:b.start(1)]+a.group(1)+s[b.end(1):];q.write_text(s);self.args[1]=p;r=self.audit();self.assertNotEqual(r.returncode,0);self.assertIn('time log mismatch',r.stderr);self.assertFalse(self.out.exists())
if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
