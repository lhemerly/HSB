#!/usr/bin/env python3
"""Generated geometric controls for the independent TetGen audit."""
from pathlib import Path
import tempfile
import unittest

import numpy as np

from audit_tetgen_surface import audit, subdivision_check


class TetgenAudit(unittest.TestCase):
    def test_single_tetrahedron_and_inverted_cell(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pts = '4 3 0 0\n0 0 0 0\n1 1 0 0\n2 0 1 0\n3 0 0 1\n'
            source = root / 'tet.smesh'
            source.write_text(pts + '4 0\n3 0 2 1\n3 0 1 3\n3 0 3 2\n3 1 2 3\n0\n0\n')
            (root / 'mesh.node').write_text(pts)
            (root / 'mesh.ele').write_text('1 4 0\n0 0 1 2 3\n')
            (root / 'mesh.face').write_text('4 0\n0 0 1 2\n1 0 1 3\n2 0 2 3\n3 1 2 3\n')
            result = audit(source, root / 'mesh')
            self.assertTrue(all(result['checks'].values()))
            self.assertAlmostEqual(result['signed_surface_volume_m3'], 1 / 6)
            self.assertAlmostEqual(result['signed_tetrahedron_volume_m3'], 1 / 6)
            (root / 'mesh.ele').write_text('1 4 0\n0 0 2 1 3\n')
            result = audit(source, root / 'mesh')
            self.assertFalse(result['checks']['positive_finite_tetrahedra'])
            self.assertFalse(result['checks']['relative_volume_error_within_1e_minus_8'])

    def test_boundary_subdivision_rejects_overlap_gap_and_displacement(self):
        original = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
        nodes = np.vstack([original, [.5, .5, 0.], [.25, .5, 0.]])
        parent = {(0, 1, 2)}
        good = {(0, 1, 3), (0, 2, 3)}
        self.assertTrue(subdivision_check(original, nodes, parent, good)['preserved'])
        self.assertFalse(subdivision_check(original, nodes, parent, {(0, 1, 3)})['preserved'])
        # Two overlapping triangles have the same summed area as the parent.
        self.assertFalse(subdivision_check(original, nodes, parent, {(0, 1, 3), (0, 1, 4)})['preserved'])
        nodes[3, 2] = 1e-8
        self.assertFalse(subdivision_check(original, nodes, parent, good)['preserved'])


if __name__ == '__main__':
    unittest.main()
