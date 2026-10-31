import unittest

import numpy as np

from pressure_link_transverse_localization import partitions


class PartitionTests(unittest.TestCase):
    def test_endpoints_empty_bins_and_energy(self):
        rows, total = partitions([0, .25, 1], [1, -2, 0], [0, 0, 3], 0, 1)
        self.assertEqual([row["count"] for row in rows], [1, 1, 0, 1])
        self.assertEqual(total, 14)
        self.assertEqual(rows[1]["signed_transverse_mean_m_s"], -2)
        self.assertIsNone(rows[2]["signed_transverse_mean_m_s"])
        self.assertAlmostEqual(sum(row["energy_share"] for row in rows), 1)

    def test_zero_and_invalid_inputs(self):
        rows, energy = partitions([.1], [0], [0], 0, 1)
        self.assertEqual(energy, 0)
        self.assertTrue(all(row["energy_share"] is None for row in rows))
        for coordinate in ([], [-.1], [1.1], [np.nan]):
            with self.subTest(coordinate=coordinate), self.assertRaises(ValueError):
                partitions(coordinate, [0] * len(coordinate), [0] * len(coordinate), 0, 1)


if __name__ == "__main__":
    unittest.main()
