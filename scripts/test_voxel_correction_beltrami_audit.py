#!/usr/bin/env python3
"""Checks the independent references and retained Beltrami audit."""
import json,unittest
from pathlib import Path
import numpy as np
from benchmark_flow_f64_evolution import reference
ROOT=Path(__file__).resolve().parents[1]
class AuditChecks(unittest.TestCase):
 def test_solution_analytic_initial_divergence_and_pressure(self):
  for n in (8,16,32):
   v,p=reference(n,.005,.05);self.assertLess(abs(p.mean()),1e-16)
   self.assertGreater(float(np.linalg.norm(p)),0.)
   # Centered periodic divergence of the separated Beltrami components is zero.
   d=sum(np.roll(v[...,k],-1,axis=2-k)-np.roll(v[...,k],1,axis=2-k) for k in range(3))
   self.assertLess(float(np.max(np.abs(d))),1e-15)
   np.testing.assert_allclose(p,-1060/2*((v*v).sum(-1)-(v*v).sum(-1).mean()),rtol=0,atol=1e-18)
 def test_audit_reports_refinement_failure_and_compares_both_modes(self):
  x=json.loads((ROOT/'data/direct-flow-validation/voxel-correction-beltrami-audit-v2/audit.json').read_text())
  self.assertFalse(x['overall_passed']);self.assertEqual(len(x['metrics']),20)
  for mode in ('legacy','corrected'):
   for backend in ('cpu','vulkan'):
    self.assertFalse(x['gates'][f'{mode}_{backend}_pressure_refinement'])
    self.assertTrue(x['gates'][f'{mode}_{backend}_velocity_refinement'])
  for backend in ('cpu','vulkan'):self.assertTrue(x['gates'][f'{backend}_corrected_mass_reduction'])
  base=ROOT/'data/direct-flow-validation/voxel-correction-beltrami-v1'
  for name, metric in x['metrics'].items():
   pieces=name.split('-');n=int(pieces[1][1:]);steps=int(pieces[2][1:]);dt=.05/steps
   velocity=np.fromfile(base/name/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
   density=np.fromfile(base/name/'density.f64',dtype='<f8').reshape(n,n,n)
   rv,rp=reference(n,.005,.05);pressure=((.004/n)/dt)**2/3*(density-density.mean())
   self.assertAlmostEqual(float(np.linalg.norm(velocity-rv)/np.linalg.norm(rv)),metric['velocity_relative_l2'],places=12)
   self.assertAlmostEqual(float(np.linalg.norm(pressure-rp)/np.linalg.norm(rp)),metric['pressure_relative_l2'],places=12)
if __name__=='__main__':unittest.main()
