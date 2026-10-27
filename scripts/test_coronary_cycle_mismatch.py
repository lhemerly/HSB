import unittest
import numpy as np
from diagnose_coronary_cycle_mismatch import decomposition,quartile_groups,phase_scan

class MismatchTests(unittest.TestCase):
    def test_scale_and_orthogonal_decomposition(self):
        u=np.array([[1.,0.,0.],[0.,1.,0.]]);w=np.array([1.,1.]);result=decomposition(u,2*u,w)
        self.assertAlmostEqual(result['fitted_initial_multiplier'],2.);self.assertAlmostEqual(result['fit_residual_relative_l2'],0.);self.assertAlmostEqual(result['endpoint_relative_l2'],1.)
        v=np.array([[0.,1.,0.],[-1.,0.,0.]])
        result=decomposition(u,v,w);self.assertAlmostEqual(result['fitted_initial_multiplier'],0.);self.assertAlmostEqual(result['cosine_similarity'],0.);self.assertAlmostEqual(result['endpoint_relative_l2'],np.sqrt(2));self.assertLess(result['identity_discrepancy'],1e-12)
    def test_invalid_velocity(self):
        u=np.ones((2,3));w=np.ones(2)
        for a,b,c in [(np.zeros_like(u),u,w),(u,np.zeros_like(u),w),(u,u[:1],w),(u,u,[1.,0.]),(u,u,[1.,np.nan])]:
            with self.assertRaises(ValueError):decomposition(a,b,c)
    def test_weighted_quartiles_and_impossible_partition(self):
        labels=quartile_groups([3.,0.,2.,1.],[1.,1.,1.,1.]);np.testing.assert_array_equal(labels,[3,0,2,1])
        with self.assertRaises(ValueError):quartile_groups([0.,1.,2.,3.],[100.,1.,1.,1.])
        with self.assertRaises(ValueError):quartile_groups([0.,1.,2.,-1.],[1.,1.,1.,1.])
    def test_phase_scan_is_one_sided_and_records_end(self):
        data=np.ones((201,2,3));data[180:]=2.;data[190]=1.;steps=np.arange(10020,11021,5)
        result=phase_scan(data,steps);self.assertEqual(result['best']['source_step'],10970);self.assertEqual(result['best']['difference_over_initial_norm'],0.);self.assertEqual(len(result['one_sided_candidates']),21);self.assertEqual(result['one_sided_candidates'][-1]['source_step'],11020)
        with self.assertRaises(ValueError):phase_scan(np.zeros_like(data),steps)
        with self.assertRaises(ValueError):phase_scan(data,steps[::-1])
if __name__=='__main__':unittest.main()
