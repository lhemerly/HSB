import unittest

import numpy as np

from coronary_cut_fields import polygon, disk_status, quadratic_integral, section


class CutFieldTests(unittest.TestCase):
    def test_triangle_and_normal_reversal(self):
        points = np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1]], dtype=float)
        center = np.array([0.,0.,.25]); n = np.array([0.,0.,1.]); signed = (points-center)@n
        edges, t, xyz, _ = polygon(points, np.arange(4), signed, center, n)
        self.assertEqual(len(edges), 3)
        np.testing.assert_allclose(xyz[:,2], .25)
        np.testing.assert_allclose(xyz, points[edges[:,0]]*(1-t[:,None])+points[edges[:,1]]*t[:,None])
        _, _, reversed_xyz, _ = polygon(points, np.arange(4), -signed, center, -n)
        np.testing.assert_allclose(np.sort(xyz,axis=0), np.sort(reversed_xyz,axis=0))

    def test_quad_intersection(self):
        points = np.array([[0,0,0],[1,0,0],[0,1,1],[0,0,1]], dtype=float)
        center = np.array([0.,0.,.5]); normal = np.array([0.,0.,1.]); signed = (points-center)@normal
        edges, _, xyz, _ = polygon(points, np.arange(4), signed, center, normal)
        self.assertEqual(len(edges), 4); np.testing.assert_allclose(xyz[:,2], .5)

    def test_disk_and_exact_affine_square(self):
        q=np.array([[-.5,-.5],[.5,-.5],[.5,.5],[-.5,.5]])
        self.assertEqual(disk_status(q, .8), (True,True))
        self.assertEqual(disk_status(q, .2), (True,False))
        self.assertAlmostEqual(quadratic_integral(2., np.array([1.,1.,1.])), 2.)
        self.assertAlmostEqual(quadratic_integral(2., np.array([0.,1.,0.])), 1./3.)
        with self.assertRaises(ValueError): quadratic_integral(0.,np.ones(3))
        with self.assertRaises(ValueError): quadratic_integral(1.,np.array([1.,np.nan,2.]))

    def test_zero_velocity_norm_rejected(self):
        points=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1]], dtype=float)
        cells=np.array([[0,1,2,3]]); center=np.array([0.,0.,.25]); normal=np.array([0.,0.,1.])
        edges,_,xyz,_=polygon(points,cells[0],(points-center)@normal,center,normal)
        area=np.linalg.norm(np.cross(xyz[1]-xyz[0],xyz[2]-xyz[0]))/2
        fields={'velocity':np.zeros((3,4,3)), 'pressure':np.tile(points[:,0],(3,1))}
        with self.assertRaises(ValueError):
            section(points,cells,center,normal,2.,fields,{'edge_keys':edges.tolist(),'area_source_squared':area})

    def test_pressure_gauge_does_not_change_mean_free_norm(self):
        points=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1]], dtype=float)
        cells=np.array([[0,1,2,3]]); center=np.array([0.,0.,.25]); normal=np.array([0.,0.,1.])
        edges,_,xyz,_=polygon(points,cells[0],(points-center)@normal,center,normal)
        area=np.linalg.norm(np.cross(xyz[1]-xyz[0],xyz[2]-xyz[0]))/2
        pressure=np.stack([points[:,0],points[:,0],2*points[:,0]])
        fields={'velocity':np.ones((3,4,3)), 'pressure':pressure}
        loop={'edge_keys':edges.tolist(),'area_source_squared':area}
        a=section(points,cells,center,normal,2.,fields,loop)
        b=section(points,cells,center,normal,2.,{'velocity':fields['velocity'],
                  'pressure':pressure+np.array([1e6,-1e6,2e6])[:,None]},loop)
        self.assertAlmostEqual(a['pressure_endpoint_mean_free_relative_l2'],1.,places=10)
        self.assertAlmostEqual(a['pressure_endpoint_mean_free_relative_l2'],b['pressure_endpoint_mean_free_relative_l2'],places=9)


if __name__ == '__main__': unittest.main()
