import unittest

import numpy as np

from coronary_cycle_outlet_strata import grouped_moments


class GroupedMomentsTests(unittest.TestCase):
    def setUp(self):
        self.owner = np.array([3, 4, 3, 4])
        self.labels = np.array([3, 4])
        self.weights = np.array([1., 2., 3., 4.])
        self.initial = np.array([[1., 0., 0.], [0., 2., 0.], [2., 0., 0.], [0., 1., 0.]])
        self.final = self.initial + np.array([[1., 0., 0.], [0., 1., 0.], [-1., 0., 0.], [0., -1., 0.]])

    def test_partitioned_moments_and_identity(self):
        count, volume, base, error = grouped_moments(self.owner, self.labels, self.weights, self.initial, self.final)
        np.testing.assert_array_equal(count, [2, 2])
        np.testing.assert_allclose(volume, [4, 6])
        np.testing.assert_allclose(base, [13, 12])
        np.testing.assert_allclose(error, [4, 6])
        self.assertAlmostEqual(float(error.sum()/base.sum()), 0.4)

    def test_rejects_missing_unknown_and_unordered_labels(self):
        for owner, labels in [(np.array([3, 3, 3, 3]), self.labels),
                              (np.array([3, 4, 5, 4]), self.labels),
                              (self.owner, np.array([4, 3])),
                              (self.owner.astype(float), self.labels)]:
            with self.subTest(owner=owner, labels=labels), self.assertRaises(ValueError):
                grouped_moments(owner, labels, self.weights, self.initial, self.final)

    def test_rejects_invalid_inputs_and_zero_regional_norm(self):
        for weights, initial, final in [(self.weights*0, self.initial, self.final),
                                        (np.array([1., 2., np.nan, 4.]), self.initial, self.final),
                                        (self.weights, self.initial*0, self.final),
                                        (self.weights, self.initial, self.final*np.nan),
                                        (self.weights[:-1], self.initial, self.final)]:
            with self.subTest(weights=weights), self.assertRaises(ValueError):
                grouped_moments(self.owner, self.labels, weights, initial, final)


if __name__ == '__main__':
    unittest.main()
