#!/usr/bin/env python3
"""Single-degree-of-freedom spring/mass check of the independent modal assembly."""
import unittest
import numpy as np
from audit_native_transient_solid import linear_modes, modal_response


class ModalReference(unittest.TestCase):
    def test_tetrahedron_reduces_to_known_spring_and_consistent_mass(self):
        length, modulus, density, traction, ramp = .01, 100000., 1000., 1., .0005
        points = length*np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
        case={'young_modulus_pa':modulus,'poisson_ratio':0.,'dynamics':{'density_kg_m3':density,'pressure_ramp_seconds':ramp},
              'boundaries':[{'type':'zero_displacement','faces':[[0,2,3]],'directions':[True,True,True]},
                            {'type':'zero_displacement','faces':[[0,1,3]],'directions':[False,True,True]},
                            {'type':'follower_pressure','faces':[[1,2,3]],'pressure_pa':-traction}]}
        expected_omega=np.sqrt(10*modulus/density)/length
        times=np.array([0.,.000125,.0005,.00075])
        for cell in [[0,1,2,3],[1,0,2,3]]:
            cells=np.array([cell]);free,omega,_,_,mass=linear_modes(points,cells,case)
            np.testing.assert_array_equal(np.flatnonzero(free),[3])
            np.testing.assert_allclose(omega,[expected_omega],rtol=1e-12)
            velocity=np.tile([1.,2.,3.],4)
            self.assertAlmostEqual(float(velocity@mass@velocity/2),density*length**3/6*7,places=14)
            reference,_=modal_response(points,cells,case,times)
            displacement=reference[0][:,1,0]
            sine=np.sin(expected_omega*times)-np.where(times>=ramp,np.sin(expected_omega*(times-ramp)),0.)
            expected=traction*length/modulus*(np.minimum(times/ramp,1)-sine/(expected_omega*ramp))
            np.testing.assert_allclose(displacement,expected,rtol=1e-12,atol=1e-20)


if __name__=='__main__':unittest.main()
