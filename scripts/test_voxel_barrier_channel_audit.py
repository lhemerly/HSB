#!/usr/bin/env python3
"""Checks for the independent channel reference and artifact audit."""
import shutil,tempfile,unittest
from pathlib import Path
import numpy as np
from audit_voxel_barrier_channel import audit,mean_reference,reference
ROOT=Path(__file__).resolve().parents[1]
class ChannelAuditTest(unittest.TestCase):
 def test_fourier_reference_obeys_heat_equation_and_flow_integral(self):
  y=np.linspace(.05,.95,19);t=1.7;dy=1e-4;dt=1e-4
  ut=(reference(y,t+dt)-reference(y,t-dt))/(2*dt)
  uyy=(reference(y+dy,t)-2*reference(y,t)+reference(y-dy,t))/dy**2
  self.assertLess(np.max(np.abs(ut-.1*uyy-.001)),1e-9)
  dense=np.linspace(0,1,4001);self.assertLess(abs(np.trapezoid(reference(dense,t),dense)-mean_reference(t)),1e-10)
  self.assertLess(np.max(np.abs(reference(np.array([0.,1.]),t))),1e-15)
 def test_audit_rejects_corrupted_barrier_and_fields(self):
  source=ROOT/'data/direct-flow-validation/voxel-barrier-channel-preflight-v1/run'
  with tempfile.TemporaryDirectory() as tmp:
   dst=Path(tmp)/'run';shutil.copytree(source,dst);audit(dst)
   flags=np.fromfile(dst/'barriers.u32',dtype='<u4');flags[0]^=np.uint32(2);flags.tofile(dst/'barriers.u32')
   with self.assertRaises(AssertionError):audit(dst)
   shutil.copy2(source/'barriers.u32',dst/'barriers.u32')
   field=np.fromfile(dst/'fields.f64',dtype='<f8');field[0]+=.1;field.tofile(dst/'fields.f64')
   with self.assertRaises(AssertionError):audit(dst)
if __name__=='__main__':unittest.main()
