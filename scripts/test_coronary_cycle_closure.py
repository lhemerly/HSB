import unittest
import numpy as np
from check_coronary_cycle_closure import field_comparison,lumped_weights,boundary_metrics

class CycleClosureTests(unittest.TestCase):
    def setUp(self):
        self.w=np.array([1.,2.,3.,4.]);self.v=np.array([[1.,0,0],[0,2.,0],[0,0,3.],[1.,2.,3.]]);self.p=np.array([1.,2.,3.,4.])
    def test_gauge_offsets_and_unchanged_fields(self):
        result=field_comparison(self.v,self.p,self.v,self.p+10,self.w)
        self.assertAlmostEqual(result['velocity_relative_l2'],0.)
        self.assertLess(result['mean_free_pressure_relative_l2'],1e-14)
        self.assertAlmostEqual(result['volume_mean_pressure_difference_source'],10.)
        self.assertGreater(result['absolute_pressure_relative_l2'],0.)
    def test_zero_norm_and_malformed_fields_are_rejected(self):
        for v,p in [(np.zeros((4,3)),self.p),(self.v,np.ones(4))]:
            with self.assertRaises(ValueError):field_comparison(v,p,v,p,self.w)
        with self.assertRaises(ValueError):field_comparison(self.v,self.p,self.v[:1],self.p,self.w)
        with self.assertRaises(ValueError):field_comparison(self.v,self.p,self.v,self.p,np.array([1.,0.,1.,1.]))
        with self.assertRaises(ValueError):field_comparison(self.v,self.p,self.v,np.array([1.,2.,3.,np.nan]),self.w)
    def test_tetrahedral_lumping_and_rejections(self):
        p=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
        w,total,minimum=lumped_weights(p,np.array([[0,1,2,3]]),1)
        np.testing.assert_allclose(w,np.full(4,1/24),rtol=0,atol=1e-15)
        self.assertAlmostEqual(total,1/6);self.assertAlmostEqual(minimum,1/6)
        with self.assertRaises(ValueError):lumped_weights(p,np.array([[0,1,2,8]]))
        with self.assertRaises(ValueError):lumped_weights(p,np.array([[0,1,2,2]]))
        with self.assertRaises(ValueError):lumped_weights(np.vstack([p,[[3,3,3]]]),np.array([[0,1,2,3]]))
    def test_boundary_balance_and_low_flow(self):
        ports=[{'label':2,'name':'inlet','is_inlet':True},{'label':3,'name':'outlet','is_inlet':False},{'label':4,'name':'quiet','is_inlet':False}]
        flow=np.array([[-1.,1.,0.],[-2.,2.,0.],[-1.,1.,0.]])
        result=boundary_metrics(flow,ports);self.assertEqual(result['rms_net_over_inlet_rms'],0.);self.assertEqual(result['endpoint_port_vector_relative_l2'],0.);self.assertIsNone(result['ports'][2]['endpoint_difference_over_cycle_rms'])
        with self.assertRaises(ValueError):boundary_metrics(np.zeros((3,3)),ports)
        with self.assertRaises(ValueError):boundary_metrics(flow,[dict(p,is_inlet=False) for p in ports])
if __name__=='__main__':unittest.main()
