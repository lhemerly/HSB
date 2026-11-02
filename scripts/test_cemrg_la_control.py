"""Independent topology and identity controls for the bounded CEMRG recipe."""
import unittest
import numpy as np
from prepare_cemrg_la_control import points, indices, select_la, mesh_xml
from audit_native_solid_patch import source_mesh


class Control(unittest.TestCase):
    def fixture(self):
        # Opposite-side tetrahedra share face (0,1,2); only the upper one is LA.
        p = np.array([[0., 0., 0.], [.01, 0., 0.], [0., .01, 0.],
                      [0., 0., .01], [0., 0., -.01], [99., 99., 99.]])
        return p, np.array([[0, 1, 2, 3], [0, 2, 1, 4]]), np.array([3, 2])

    def test_cut_load_and_original_identity(self):
        p, c, tags = self.fixture()
        m = select_la(p, c, tags, np.array([[1, 2, 3]]))
        self.assertEqual(np.sort(m['fixed'], axis=1).tolist(), [[0, 1, 2]])
        self.assertEqual(m['free_faces'], 2)
        self.assertEqual(m['source_cell_ids'].tolist(), [0])
        self.assertEqual(m['source_vertex_ids'].tolist(), [0, 1, 2, 3])
        actual_p, actual_c = source_mesh(mesh_xml(m))
        np.testing.assert_array_equal(actual_p, p[:4])
        np.testing.assert_array_equal(actual_c, c[:1])
        # A disconnected unused source node must not enter the control mesh.
        self.assertEqual(len(actual_p), 4)

    def test_pressure_on_removed_tissue_interface_rejects(self):
        p, c, tags = self.fixture()
        with self.assertRaisesRegex(ValueError, 'overlapping'):
            select_la(p, c, tags, np.array([[0, 1, 2]]))

    def test_degenerate_source_and_wrong_types_reject(self):
        with self.assertRaisesRegex(ValueError, 'kind or width'):
            indices(b'1\nHx 0 1 2 3 3\n', b'Tt', 5, 100)
        with self.assertRaisesRegex(ValueError, 'indices/tags'):
            indices(b'1\nTt 0 1 -2 3 3\n', b'Tt', 5, 100)
        p, c, tags = self.fixture()
        with self.assertRaisesRegex(ValueError, 'duplicate'):
            select_la(p, np.vstack([c, c[:1]]), np.array([3, 2, 3]),
                      np.array([[1, 2, 3]]))

    def test_explicit_micrometre_conversion(self):
        p = points(b'4\n0 0 0\n10000 0 0\n0 10000 0\n0 0 10000\n')
        np.testing.assert_array_equal(p, np.eye(4, 3, k=-1) * .01)


if __name__ == '__main__':
    unittest.main()
