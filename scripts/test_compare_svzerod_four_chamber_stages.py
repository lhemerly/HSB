#!/usr/bin/env python3
"""Guard exact stage-index alignment and field comparison."""
import unittest
import compare_svzerod_four_chamber_stages as s


class StageComparisonGuards(unittest.TestCase):
    def test_exact_stage_grid_and_endpoint_disagreement(self):
        heart=[{'x':i/12} for i in range(13)]
        external=[{'x':0.},{'x':.5},{'x':1.}]
        r=s.stage_comparison(external,heart,2,12)['x']
        self.assertAlmostEqual(r['endpoint_max_abs'],0.)
        self.assertAlmostEqual(r['stage_max_abs'],0.)
        external[1]['x']=1.
        r=s.stage_comparison(external,heart,2,12)['x']
        self.assertAlmostEqual(r['endpoint_max_abs'],.5)
        self.assertAlmostEqual(r['stage_max_abs'],1/3)

    def test_rejects_incompatible_grid_and_nonfinite(self):
        with self.assertRaises(ValueError):s.stage_comparison([{'x':0.}]*3,[{'x':0.}]*5,2,4)
        ext=[{'x':0.},{'x':float('nan')},{'x':1.}]
        with self.assertRaises(ValueError):s.stage_comparison(ext,[{'x':0.}]*13,2,12)


if __name__=='__main__':unittest.main()
