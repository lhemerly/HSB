import unittest
import numpy as np
from audit_tetra_voxel_reference import components

class ConnectivityTests(unittest.TestCase):
    def test_face_diagonal_and_corner_distinctions(self):
        n=3;mask=np.zeros(n**3,dtype=np.uint8)
        for x,y,z in [(0,0,0),(1,1,0),(2,2,1)]:mask[(z*n+y)*n+x]=1
        self.assertEqual(components(mask,n),[1,1,1]);self.assertEqual(components(mask,n,True),[2,1])
    def test_no_periodic_wrap(self):
        n=4;mask=np.zeros(n**3,dtype=np.uint8);mask[0]=1;mask[n-1]=1
        self.assertEqual(components(mask,n),[1,1]);self.assertEqual(components(mask,n,True),[1,1])
    def test_empty(self):self.assertEqual(components(np.zeros(8,dtype=np.uint8),2),[])
if __name__=='__main__':unittest.main()
