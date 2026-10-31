#!/usr/bin/env python3
"""Failure-retention and integrity checks for bifurcation diagnostics."""
import copy,json,re,shutil,subprocess,sys,tempfile,unittest
from pathlib import Path
if len(sys.argv)!=13:raise SystemExit('usage: test_svoned_bifurcation_advection_audits.py INPUT REFINED SOURCE PATCHED PRIOR_NATIVE U10 U20 M10 M20 HEART NOSTAB_MANIFEST DEEP_MANIFEST')
ARGS=[Path(x).resolve() for x in sys.argv[1:]];HERE=Path(__file__).resolve().parent
class AuditTests(unittest.TestCase):
    def setUp(self):self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name);self.out=self.root/'report.json';self.args=ARGS[:10].copy()
    def main_audit(self):return subprocess.run([sys.executable,str(HERE/'audit_svoned_bifurcation_advection.py'),*map(str,self.args),str(self.out)],capture_output=True,text=True,timeout=90)
    def manifest(self,original):
        d=json.loads(original.read_text());
        for key in ('input','heart','prior','exits','baseline'):
            if key in d:d[key]=str(Path(d[key]).resolve())
        for group in ('runs','stabilized_failures'):
            for entry in d.get(group,{}).values():
                for key in ('input','directory'):
                    if key in entry:entry[key]=str(Path(entry[key]).resolve())
        return d
    def run_manifest(self,script,data):
        p=self.root/'manifest.json';p.write_text(json.dumps(data));return subprocess.run([sys.executable,str(HERE/script),str(p),str(self.out)],capture_output=True,text=True,timeout=90)
    def test_retains_intervention_failures(self):
        r=self.main_audit();self.assertEqual(r.returncode,1,r.stderr);d=json.loads(self.out.read_text());self.assertEqual(d['status'],'failed');self.assertFalse(d['hypothesis_pressure_below_120_pa']);self.assertFalse(d['checks']['unmodified-refinement-pressure'])
    def test_source_patch_tampering_rejected(self):
        p=self.root/'patched';shutil.copytree(self.args[3],p);q=p/'Code/Source/cvOneDMaterialOlufsen.cxx';q.write_bytes(q.read_bytes()+b'\n');self.args[3]=p;r=self.main_audit();self.assertNotEqual(r.returncode,0);self.assertFalse(self.out.exists())
    def test_modified_heart_rejected(self):
        p=self.root/'heart.json';shutil.copyfile(self.args[9],p);p.write_bytes(p.read_bytes()+b' ');self.args[9]=p;r=self.main_audit();self.assertNotEqual(r.returncode,0);self.assertFalse(self.out.exists())
    def test_refined_input_tampering_rejected(self):
        p=self.root/'input.in';p.write_bytes(self.args[1].read_bytes()+b' ');self.args[1]=p;r=self.main_audit();self.assertNotEqual(r.returncode,0);self.assertFalse(self.out.exists())
    def test_duplicate_logged_time_is_rejected(self):
        p=self.root/'native';shutil.copytree(self.args[5],p);q=p/'oned.log';s=q.read_text();matches=list(re.finditer(r'Time\s*=\s*([0-9.eE+-]+)',s));a,b=matches[:2];s=s[:b.start(1)]+a.group(1)+s[b.end(1):];q.write_text(s);self.args[5]=p;r=self.main_audit();self.assertNotEqual(r.returncode,0);self.assertIn('time log mismatch',r.stderr);self.assertFalse(self.out.exists())
    def test_nonzero_exit_withholds_nostab_comparisons(self):
        d=self.manifest(ARGS[10]);e=json.loads(Path(d['exits']).read_text());e['40fine']=1;p=self.root/'exits.json';p.write_text(json.dumps(e));d['exits']=str(p);r=self.run_manifest('audit_svoned_bifurcation_nostab.py',d);self.assertEqual(r.returncode,1,r.stderr);x=json.loads(self.out.read_text());self.assertEqual(x['nostab_status'],'withheld');self.assertNotIn('heart_comparison',x)
    def test_deep_nonzero_exit_withholds_comparisons(self):
        d=self.manifest(ARGS[11]);e=json.loads(Path(d['exits']).read_text());e['deep']=1;p=self.root/'exits.json';p.write_text(json.dumps(e));d['exits']=str(p);r=self.run_manifest('audit_svoned_bifurcation_nostab_deeper.py',d);self.assertEqual(r.returncode,1,r.stderr);x=json.loads(self.out.read_text());self.assertEqual(x['deep_status'],'withheld');self.assertNotIn('heart_comparison',x)
    def test_stale_inlet_withholds_nostab_comparisons(self):
        d=self.manifest(ARGS[10]);src=Path(d['runs']['20standard']['directory']);dest=self.root/'run';shutil.copytree(src,dest);p=dest/'results_bifurcation_RCR_seg0_flow.dat';lines=p.read_text().splitlines();row=lines[0].split();row[20]='0';lines[0]=' '.join(row);p.write_text('\n'.join(lines)+'\n');d['runs']['20standard']['directory']=str(dest);r=self.run_manifest('audit_svoned_bifurcation_nostab.py',d);self.assertEqual(r.returncode,1,r.stderr);x=json.loads(self.out.read_text());self.assertEqual(x['nostab_status'],'withheld');self.assertFalse(x['checks']['20standard-qualified'])
if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
