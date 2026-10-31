#!/usr/bin/env python3
"""Check startup-window indexing and retention of the first-step mismatch."""
import unittest
from unittest.mock import patch
import compare_svzerod_four_chamber_startup_stages as s


class StartupWindowGuards(unittest.TestCase):
    def test_recorded_input_rounding_and_mismatch(self):
        volumes=[2.]*10;flows=[3.]*6
        text=' '.join(map(str,[1.]*51+volumes+flows))
        self.assertEqual(s.validate_recorded_initial(text,volumes,flows),0.)
        rounded=volumes.copy();rounded[0]+=1e-15
        self.assertLess(s.validate_recorded_initial(text,rounded,flows),1e-14)
        changed=volumes.copy();changed[0]+=.01
        with self.assertRaises(ValueError):s.validate_recorded_initial(text,changed,flows)
        with self.assertRaises(ValueError):s.validate_recorded_initial('nan',volumes,flows)

    def test_first_step_mismatch_does_not_leak_to_later_window(self):
        ext=[{'x':10.},{'x':1.},{'x':2.},{'x':3.},{'x':4.}]
        heart=[{'x':i/3} for i in range(13)];full={'x':{'scale':4.}}
        with patch.object(s,'INTERVALS',4),patch.object(s,'DENSE',12):
            self.assertGreater(s.window_metrics(ext,heart,full,0)['x']['stage_max_normalized'],.5)
            self.assertAlmostEqual(s.window_metrics(ext,heart,full,1)['x']['stage_max_normalized'],0.)
            with self.assertRaises(ValueError):s.window_metrics(ext,heart,full,4)


if __name__=='__main__':unittest.main()
