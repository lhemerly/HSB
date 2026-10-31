#!/usr/bin/env python3
import copy
import unittest

from compare_pipe_continuity_controls import compare


class ControlsTest(unittest.TestCase):
    def test_matching_and_mutations(self):
        base = {'schema':'heart-svmultiphysics-pipe-fluid-probe-v1', 'physical_units_verified':False,
                'external_solver_comparison':False, 'coupled_fsi':False,
                'fluid_sparse_relative_tolerance':1e-11, 'weak_continuity_absolute':1e-10,
                'weak_continuity_relative':1e-7, 'source_coordinate_scale_for_probe':1.,
                'port_start_pressure':50_000., 'port_end_pressure':0., 'fluid_vertices':1,
                'fluid_tetrahedra':1, 'velocity_nodes':1, 'port_faces':1,
                'step':{'dt':1e-4, 'velocity':[[1., 2., 3.]], 'pressure':[4.]}}
        a = {**base, 'mode':'step_tight', 'weak_continuity_enabled':False}
        b = copy.deepcopy({**base, 'mode':'step_continuity', 'weak_continuity_enabled':True})
        self.assertTrue(compare(a, b)['checks_passed'])
        for mutation in ('velocity', 'pressure', 'mode', 'tolerance', 'mesh'):
            altered = copy.deepcopy(b)
            if mutation == 'velocity': altered['step']['velocity'][0][0] += 1e-12
            if mutation == 'pressure': altered['step']['pressure'][0] += 1e-12
            if mutation == 'mode': altered['weak_continuity_enabled'] = False
            if mutation == 'tolerance': altered['fluid_sparse_relative_tolerance'] = 1e-9
            if mutation == 'mesh': altered['fluid_tetrahedra'] = 2
            with self.assertRaises(ValueError):
                compare(a, altered)


if __name__ == '__main__':
    unittest.main()
