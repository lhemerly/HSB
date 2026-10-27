#!/usr/bin/env python3
"""Independent 12-grid checks for the mixed-flow Fourier cross-check."""
import unittest
import numpy as np
from direct_mixed_velocity_pressure import direct12
from periodic_velocity_pressure import recover


class MixedPressureTests(unittest.TestCase):
    def test_direct_taylor_green_pressure_and_projection(self):
        n=12;amp=.004;rho=1060.;a=(np.arange(n)+.5)*2*np.pi/n
        z,y,x=np.meshgrid(a,a,a,indexing='ij')
        u=amp*np.stack((np.sin(x)*np.cos(y),-np.cos(x)*np.sin(y),np.zeros_like(z)),axis=-1)
        exact=rho*amp**2/4*(np.cos(2*x)+np.cos(2*y));exact-=exact.mean()
        v,p=direct12(u);calculated=recover(u,.004,rho)
        self.assertLess(np.linalg.norm(v-u)/np.linalg.norm(u),1e-12)
        self.assertLess(np.linalg.norm(p-exact)/np.linalg.norm(exact),1e-12)
        self.assertLess(np.linalg.norm(p-calculated['pressure'])/np.linalg.norm(exact),1e-12)
    def test_direct_rejects_bad_inputs(self):
        with self.assertRaises(ValueError):direct12(np.zeros((8,8,8,3)))
        field=np.zeros((12,12,12,3));field[0,0,0,0]=float('nan')
        with self.assertRaises(ValueError):direct12(field)


if __name__=='__main__':unittest.main()
