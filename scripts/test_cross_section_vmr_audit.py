#!/usr/bin/env python3
import math
import unittest
import numpy as np
from validate_cross_section_vmr_multicontour import selected_area


def prisms(specs,n=32):
    vertices=[];triangles=[]
    for cx,cy,a,b in specs:
        base=len(vertices)
        for z in (0.,0.04):
            for i in range(n):
                t=2*math.pi*i/n;vertices.append((cx+a*math.cos(t),cy+b*math.sin(t),z))
        for i in range(n):
            j=(i+1)%n;triangles.extend(((base+i,base+j,base+j+n),(base+i,base+j+n,base+i+n)))
    return np.array(vertices),np.array(triangles)

class IndependentAuditTests(unittest.TestCase):
    def test_disjoint_ellipses_and_ambiguity(self):
        points,triangles=prisms([(0.,0.,0.004,0.002),(0.02,0.,0.003,0.001)])
        x=selected_area(points,triangles,np.array((0.02,0.,0.02)),np.array((0.,0.,1.)))
        exact=16*0.003*0.001*math.sin(2*math.pi/32)
        self.assertEqual(x['contours'],2);self.assertEqual(x['segments'],64)
        self.assertLess(abs(x['area_m2']-exact),1e-17);self.assertLess(x['closure_m'],1e-12)
        with self.assertRaises(ValueError):selected_area(points,triangles[2:],np.array((0.02,0.,0.02)),np.array((0.,0.,1.)))
        with self.assertRaises(ValueError):selected_area(points,triangles,np.array((0.01,0.,0.02)),np.array((0.,0.,1.)))
        p,t=prisms([(0.,0.,0.004,0.004),(0.,0.,0.001,0.001)])
        with self.assertRaises(ValueError):selected_area(p,t,np.array((0.,0.,0.02)),np.array((0.,0.,1.)))

if __name__=='__main__':unittest.main(verbosity=2)
