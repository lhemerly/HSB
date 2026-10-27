#!/usr/bin/env python3
import shutil,tempfile,unittest
from pathlib import Path
import numpy as np
from audit_voxel_barrier_rest_correction import audit
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT/'data/direct-flow-validation/voxel-barrier-rest-correction-v3'
class AuditTest(unittest.TestCase):
 def test_negative_holdout_and_positive_profiles_are_consistent(self):
  p=audit(BASE/'p-n8-d1-corrected-cpu');m=audit(BASE/'m-n8-d1-corrected-cpu')
  self.assertLess(np.max(np.abs(np.array(p['profile_m_s'])+np.array(m['profile_m_s']))),1e-7)
  self.assertLess(m['profile_relative_l2'],.02);self.assertLess(m['flow_relative_error'],.02)
 def test_corrupted_fields_and_barriers_are_rejected(self):
  source=BASE/'m-n8-d1-corrected-cpu'
  with tempfile.TemporaryDirectory() as tmp:
   d=Path(tmp)/'run';shutil.copytree(source,d);audit(d)
   flags=np.fromfile(d/'barriers.u32',dtype='<u4');flags[0]^=np.uint32(2);flags.tofile(d/'barriers.u32')
   with self.assertRaises(AssertionError):audit(d)
   shutil.copy2(source/'barriers.u32',d/'barriers.u32')
   f=np.fromfile(d/'fields.f64',dtype='<f8');f[0]+=.1;f.tofile(d/'fields.f64')
   with self.assertRaises(AssertionError):audit(d)
if __name__=='__main__':unittest.main()
