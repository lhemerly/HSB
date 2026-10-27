import unittest

import numpy as np

from coronary_cut_section import sections


def cube(offset=0.):
    p = np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],
                  [0,0,1],[1,0,1],[1,1,1],[0,1,1]], dtype=float)
    p[:, 0] += offset
    f = np.array([[0,2,1],[0,3,2],[4,5,6],[4,6,7],
                  [0,1,5],[0,5,4],[1,2,6],[1,6,5],
                  [2,3,7],[2,7,6],[3,0,4],[3,4,7]])
    return p, f


class CutSectionTests(unittest.TestCase):
    def test_closed_loop_and_normal_reversal(self):
        p, f = cube(); labels = np.ones(len(f), dtype=int); c = [.5,.5,.5]
        a = sections(p, f, labels, c, [0,0,1], .8)
        b = sections(p, f, labels, c, [0,0,-1], .8)
        self.assertTrue(a['accepted'] and b['accepted'])
        self.assertEqual(len(a['loops']), 1)
        self.assertAlmostEqual(a['loops'][0]['area_source_squared'], 1.)
        self.assertAlmostEqual(a['loops'][0]['perimeter_source'], 4.)
        self.assertAlmostEqual(a['loops'][0]['area_source_squared'], b['loops'][0]['area_source_squared'])

    def test_multiple_and_partial_loops_are_not_accepted(self):
        a, fa = cube(); b, fb = cube(3)
        p = np.vstack([a,b]); f = np.vstack([fa,fb+len(a)]); labels = np.ones(len(f), dtype=int)
        small = sections(p, f, labels, [.5,.5,.5], [0,0,1], .2)
        self.assertFalse(small['accepted']); self.assertEqual(small['selection_count'], 1)
        big = sections(p, f, labels, [.5,.5,.5], [0,0,1], 4.)
        self.assertFalse(big['accepted']); self.assertEqual(big['selection_count'], 2)

    def test_rejects_plane_vertex_and_broken_boundary(self):
        p, f = cube(); labels = np.ones(len(f), dtype=int)
        with self.assertRaises(ValueError):
            sections(p, f, labels, [.5,.5,0], [0,0,1], .8)
        with self.assertRaises(ValueError):
            sections(p, f[:-1], labels[:-1], [.5,.5,.5], [0,0,1], .8)


if __name__ == '__main__':
    unittest.main()
