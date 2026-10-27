#!/usr/bin/env python3
"""Check the zero-drift analytical solution and matched-case audit."""
import json,unittest
from pathlib import Path
import numpy as np
import translated_abc_reference as abc
ROOT=Path(__file__).resolve().parents[1]
class DriftControlTest(unittest.TestCase):
 def test_zero_drift_exact_identities(self):
  saved=abc.DRIFT.copy()
  try:
   abc.DRIFT=np.zeros(3)
   for n in (12,24):
    r=abc.identities(n,.04)
    self.assertLess(r['maximum_divergence_s_inv'],1e-10)
    self.assertLess(r['maximum_curl_mismatch_s_inv'],1e-10)
    self.assertLess(r['maximum_momentum_residual_m_s2'],1e-10)
    self.assertLess(r['analytical_pressure_reconstruction_relative_error'],1e-10)
  finally:abc.DRIFT=saved
 def test_reported_fine_drift_ratio(self):
  p=ROOT/'data/direct-flow-validation/adaptive-initializer-drift-isolation-audit-v1/audit.json';r=json.loads(p.read_text());x=r['seed_metrics']['48-653']
  self.assertAlmostEqual(x['zero_drift_initial_pressure_error']/x['drift_initial_pressure_error'],r['hypothesis']['observed_ratio'],places=14)
  self.assertFalse(r['hypothesis']['supported_by_this_pair'])
  self.assertFalse(r['gates']['relaxed_cpu_pressure_refinement'])
  self.assertTrue(r['gates']['equilibrium_cpu_pressure_refinement'])
if __name__=='__main__':unittest.main()
