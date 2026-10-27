#!/usr/bin/env python3
"""Analytical and invalid-input tests for periodic pressure recovery."""
import unittest
import numpy as np
from direct_periodic_velocity_pressure import direct
from periodic_velocity_pressure import recover


class PeriodicPressureTests(unittest.TestCase):
    def test_taylor_green_exact_pressure(self):
        n=16;amplitude=.004;rho=1060.;angle=(np.arange(n)+.5)*2*np.pi/n
        z,y,x=np.meshgrid(angle,angle,angle,indexing='ij')
        u=amplitude*np.stack((np.sin(x)*np.cos(y),-np.cos(x)*np.sin(y),np.zeros_like(z)),axis=-1)
        p=rho*amplitude**2/4*(np.cos(2*x)+np.cos(2*y));p-=p.mean()
        result=recover(u,.004,rho)
        self.assertLess(np.linalg.norm(result['pressure']-p)/np.linalg.norm(p),1e-12)
        self.assertLess(result['relative_velocity_change'],1e-12)
        self.assertLess(result['pressure_residual'],1e-10)
    def test_zero_and_uniform_flow_have_zero_pressure(self):
        for velocity in (np.zeros((8,8,8,3)),np.ones((8,8,8,3))*.003):
            r=recover(velocity,.004,1060.)
            self.assertLess(np.max(abs(r['pressure'])),1e-20)
            self.assertLess(r['divergence_normalized'],1e-10)
    def test_direct_dft_for_general_field(self):
        rng=np.random.default_rng(107)
        u=rng.normal(size=(8,8,8,3))*.001
        recovered=recover(u,.004,1060.);v,p=direct(u,.004,1060.)
        self.assertLess(np.linalg.norm(v-recovered['velocity'])/np.linalg.norm(u),1e-12)
        self.assertLess(np.linalg.norm(p-recovered['pressure'])/np.linalg.norm(p),1e-12)
    def test_reject_invalid_inputs(self):
        u=np.zeros((8,8,8,3));u[0,0,0,0]=float('nan')
        with self.assertRaises(ValueError):recover(u,.004,1060.)
        with self.assertRaises(ValueError):recover(np.zeros((7,8,8,3)),.004,1060.)
        with self.assertRaises(ValueError):recover(np.zeros((8,8,8,3)),0.,1060.)


if __name__=='__main__':unittest.main()
