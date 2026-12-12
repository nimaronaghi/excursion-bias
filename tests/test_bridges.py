"""Brownian bridge checks against reflection, two absorbing walls and renewal."""

import math
import unittest

import numpy as np
from numpy.testing import assert_array_equal
from scipy.special import ndtr

from excursion_bias.bridges import bridge_counts, bridge_tv_bound


class _Draws:
    """Supply one vector of increments and one vector of uniforms per step."""

    def __init__(self, increments, uniforms):
        self.increments = iter(increments)
        self.uniforms = iter(uniforms)

    def normal(self, loc, scale, size):
        return np.asarray(next(self.increments))

    def random(self, size):
        return np.asarray(next(self.uniforms))


def _lower_exit_cdf(t, depth, height):
    """Integrated outward flux at the lower absorbing wall."""
    width = depth + height
    k = np.pi * np.arange(1, 40)
    tail = 2 * np.sin(k * depth / width) * np.exp(-0.5 * t * (k / width) ** 2) / k
    return height / width - tail.sum()


class BridgeTests(unittest.TestCase):
    def test_overlap_and_one_stage_per_step(self):
        # At x = y = 0 each probability is exp(-1/2). A uniform of 0.5
        # therefore triggers both sides, leaving the void row empty for it.
        u = [[0.1, 0.9, 0.5], [0.9, 0.1, 0.5], [0.5] * 3, [0.5] * 3]
        draws = _Draws(np.zeros((4, 3)), u)
        counts = bridge_counts(np.arange(5) / 16, 0.125, 0.125, 3, draws)
        assert_array_equal(counts, [[2, 1, 0, 0], [2, 1, 0, 0], [1, 0, 0, 0], [0, 0, 2, 1]])

    def test_repeat_ignores_prior_upper_hit(self):
        draws = _Draws([[0.3], [-0.9], [0.61], [-0.66]], [[0.5]] * 4)
        counts = bridge_counts(np.arange(5) / 16, 0.5, 0.25, 1, draws)
        assert_array_equal(counts, [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 0], [0, 0, 0, 1]])

    def test_normalization_and_hit_distributions(self):
        depth, height = 1.5, 1.0
        size = 8192
        edges = np.arange(65) / 4
        counts = bridge_counts(edges, depth, height, size, np.random.default_rng(589))
        self.assertEqual(counts.shape, (4, len(edges) - 1))
        self.assertTrue(np.issubdtype(counts.dtype, np.integer))
        self.assertTrue(np.all(counts >= 0))
        self.assertTrue(np.all(counts.sum(axis=1) <= size))
        self.assertTrue(np.all(counts[2] <= counts[1]))
        cumulative = counts.cumsum(axis=1) / size
        self.assertTrue(np.all(cumulative[3] <= cumulative[1]))

        # Strong Markov gives three independent one-way durations for the
        # separated repeat. Their sum has the hitting law of distance 3d.
        for index in (4, 16, 64):
            t = edges[index]
            expected = np.array(
                [
                    2 * ndtr(-height / np.sqrt(t)),
                    2 * ndtr(-depth / np.sqrt(t)),
                    _lower_exit_cdf(t, depth, height),
                    2 * ndtr(-3 * depth / np.sqrt(t)),
                ]
            )
            se = np.sqrt(expected * (1 - expected) / size)
            error = np.abs(cumulative[:, index - 1] - expected)
            with self.subTest(t=t):
                self.assertTrue(np.all(error <= 6 * se + 1 / size), (error, se))

    def test_internal_substeps_and_bound(self):
        coarse = np.arange(5) / 4
        fine = np.arange(17) / 16
        a = bridge_counts(coarse, 1.5, 0.5, 256, np.random.default_rng(10))
        b = bridge_counts(fine, 1.5, 0.5, 256, np.random.default_rng(10))
        assert_array_equal(a, b.reshape(4, 4, 4).sum(axis=2))
        for repeat, width in ((True, 1.5), (False, 2.0)):
            bound = bridge_tv_bound(coarse, 1.5, 0.5, repeat=repeat)
            expected = 2 * 16 * math.erfc(width / math.sqrt(2 / 16))
            self.assertAlmostEqual(bound / expected, 1, places=12)
        self.assertEqual(bridge_tv_bound(coarse, 0.01, 0.5), 1)

    def test_invalid_arguments(self):
        rng = np.random.default_rng(0)
        for edges in ([], [0], [1, 2], [0, 0], [0, 1, 1.5], [0, np.nan], [[0, 1]]):
            with self.subTest(edges=edges), self.assertRaises(ValueError):
                bridge_counts(edges, 1, 1, 1, rng)
        for args in ((-1, 1, 8), (1, 0, 8), (1, np.inf, 8), (1, 1, 0), (1, 1, 1.5)):
            with self.subTest(args=args), self.assertRaises(ValueError):
                bridge_counts([0, 1], *args, rng)
