import unittest

import numpy as np
from numpy.testing import assert_allclose

from excursion_bias.bounds import allowance, count_curvature, count_deficit
from excursion_bias.confirm import mesh
from excursion_bias.walks import record_maxima


class CurvatureTests(unittest.TestCase):
    def test_curvature_matches_independent_barrier_shifts(self):
        for g in [mesh()[0], np.geomspace(0.1, 4, 33), np.array([0.25, 1.2, 1.4])]:
            for b in [1.2, 1.686, 2.1]:
                h = 0.002
                m, n, center, p, q = [count_deficit(g, b + j * h) for j in range(-2, 3)]
                numerical = (-m + 16 * n - 30 * center + 16 * p - q) / (12 * h**2)
                assert_allclose(count_curvature(g, b), numerical, atol=2e-9)
                self.assertGreaterEqual(count_curvature(g, b) + center / (5 * g[0] / 6), 0)

    def test_confirmation_settings(self):
        grid, ix = mesh()
        assert_allclose(grid[ix], [1 / 8, 1, 1.5])
        assert_allclose(np.diff(grid), 1 / 512)
        left, right, early = allowance()
        self.assertTrue(0 < left < right)
        self.assertTrue(0 < early < 0.00047)
        self.assertLess(sum(allowance()), 0.00117)

    def test_invalid_edges_are_rejected_before_sampling(self):
        for ix in ([0, 1], [0, 2, 2], [0, 3, 2], [0.0, 2.0], [1, 2]):
            with self.assertRaises(ValueError):
                record_maxima([1, 2, 3], ix, 4, np.random.default_rng(0))
