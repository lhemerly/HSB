#!/usr/bin/env python3
"""Finite-input and moment-preservation checks for the reanchoring fixture."""
import hashlib,json,subprocess,tempfile,unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];BIN=ROOT/'target/release/examples/pressure_reanchor_seed';N=12
class SeedTests(unittest.TestCase):
 def setUp(self):
  self.tmp=tempfile.TemporaryDirectory();self.d=Path(self.tmp.name);self.original=self.d/'original';self.relaxed=self.d/'relaxed'
  p=np.broadcast_to(np.array([1/3]+[1/18]*6+[1/36]*12,dtype='<f4'),(N**3,19)).copy();p.tofile(self.original)
  q=p.astype('<f8');q[:,0]+=1e-4;q[:,1]-=1e-4;q.tofile(self.relaxed)
 def tearDown(self):self.tmp.cleanup()
 def run_case(self,name):return subprocess.run([str(BIN),str(self.original),str(self.relaxed),str(N),str(self.d/name)],capture_output=True,timeout=10)
 def test_valid_projection_and_unchanged_inputs(self):
  before=[hashlib.sha256(p.read_bytes()).hexdigest() for p in (self.original,self.relaxed)];p=self.run_case('out');self.assertEqual(p.returncode,0,p.stderr)
  r=json.loads((self.d/'out/report.json').read_text());self.assertTrue(r['passed']);self.assertGreater(r['kinetic_population_difference_l2'],0)
  self.assertLessEqual(r['max_moment_error_f64'],1e-12);self.assertLessEqual(r['max_moment_error_f32'],2e-7)
  self.assertEqual(before,[hashlib.sha256(p.read_bytes()).hexdigest() for p in (self.original,self.relaxed)])
 def test_bad_lengths_and_nonfinite_or_nonpositive_values(self):
  data=self.relaxed.read_bytes();self.relaxed.write_bytes(data[:-1]);self.assertNotEqual(self.run_case('short').returncode,0)
  self.relaxed.write_bytes(data+b'\x00');self.assertNotEqual(self.run_case('long').returncode,0)
  for value,name in [(float('nan'),'nan'),(0.,'zero'),(-1.,'negative'),(float('inf'),'inf')]:
   q=np.frombuffer(data,dtype='<f8').copy();q[0]=value;q.tofile(self.relaxed);self.assertNotEqual(self.run_case(name).returncode,0)
if __name__=='__main__':unittest.main()
