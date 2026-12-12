"""Continuum exit probabilities and both unnormalized shift derivatives."""

import math
import unittest
from itertools import pairwise

import numpy as np
from scipy.integrate import quad_vec

from excursion_bias.exit_theory import _image_bin, _spectral_bin, brownian_exit


def _flux(t, distance, width):
    """Independent time-domain integrand for the image density and derivatives."""
    z = distance + 2 * width * np.arange(-18, 19)
    squared = z**2 / t
    weights = np.exp(-squared / 2) / (math.sqrt(2 * math.pi) * t**1.5)
    return np.array([z, 1 - squared, z * (squared - 3) / t]) @ weights


class ExitTheoryTests(unittest.TestCase):
    def test_eventual_splitting_probabilities_and_responses(self):
        a, b = 2.71, 1.686
        edges = np.r_[0, np.geomspace(0.005, 1200, 100), np.inf]
        for side, sign, other in (("lower", -1, b), ("upper", 1, a)):
            with self.subTest(side=side):
                expected = np.array([other / (a + b), sign / (a + b), 0])
                one = np.array(brownian_exit([0, np.inf], a, b, side))
                np.testing.assert_array_equal(one[:, 0], expected)
                result = np.array(brownian_exit(edges, a, b, side))
                self.assertTrue(np.all(result[0] >= 0))
                np.testing.assert_allclose(result.sum(axis=1), expected, atol=1e-14, rtol=0)

    def test_independent_quadrature_including_switch_and_wide_bin(self):
        a, b = 0.43, 0.57
        edges = np.array([0, 0.025, 0.11, 0.36, 0.7, 1.4])
        for side, sign, d in (("lower", 1, a), ("upper", -1, b)):
            with self.subTest(side=side):
                reference = []
                for lo, hi in pairwise(edges):
                    values, _ = quad_vec(
                        _flux, lo, hi, args=(d, a + b), epsabs=1e-14, epsrel=1e-13
                    )
                    reference.append(values * [1, sign, 1])
                np.testing.assert_allclose(
                    brownian_exit(edges, a, b, side),
                    np.array(reference).T,
                    atol=8e-14,
                    rtol=0,
                )

    def test_tiny_early_probability_has_correct_relative_scale(self):
        # At 30 sigma the leading term is below 1e-196. Any absolute-error
        # test at ordinary double precision would also pass an all-zero answer.
        for z in (12.0, 20.0, 30.0):
            with self.subTest(z=z):
                t = 1 / z**2
                x = math.sqrt(2 / math.pi) * z * math.exp(-0.5 * z**2)
                expected = [math.erfc(z / math.sqrt(2)), -x, x / t]
                actual = np.array(brownian_exit([0, t], 1, 1))[:, 0]
                np.testing.assert_allclose(actual, expected, atol=0, rtol=3e-13)

    def test_opposite_wall_matters_even_in_an_early_tail(self):
        # The first reflected image has almost the same weight as the direct one.
        a, b, t = 1.0, 0.0002, 0.01
        reference, _ = quad_vec(_flux, 0, t, args=(a, a + b), epsabs=1e-55, epsrel=1e-13)
        actual = np.array(brownian_exit([0, t], a, b))[:, 0]
        np.testing.assert_allclose(actual, reference, atol=0, rtol=2e-12)

    def test_series_agree_through_overlap(self):
        grid = np.linspace(1 / 8, 1 / 4, 9)
        for x in (0.03, 0.37, 0.5, 0.86, 0.99):
            with self.subTest(x=x):
                image = _image_bin(grid[:-1], grid[1:], x, 1)
                spectral = _spectral_bin(grid[:-1], grid[1:], x, 1 - x)
                np.testing.assert_allclose(image, spectral, atol=2e-14, rtol=0)

    def test_narrow_intervals_across_both_representations(self):
        a, b = 0.43, 0.57
        for lo in (0.013, 0.15, 0.25, 0.41, 1.2):
            with self.subTest(lo=lo):
                hi = np.nextafter(lo, np.inf)
                integral = np.array(brownian_exit([lo, hi], a, b))[:, 0]
                np.testing.assert_allclose(
                    integral / (hi - lo),
                    _flux(lo, a, a + b),
                    rtol=5e-12,
                    atol=1e-14,
                )

    def test_late_bins_use_survival_not_saturated_cdfs(self):
        # In a symmetric interval, mode 1 has zero first derivative.
        # The leading contribution to d1 comes from mode 2 instead.
        start = 12.0
        p, d1, d2 = brownian_exit([start, np.inf], 0.5, 0.5)
        q = math.exp(-0.5 * math.pi**2 * start)
        expected = [2 * q / math.pi, -2 * q**4, -2 * math.pi * q]
        np.testing.assert_allclose([p[0], d1[0], d2[0]], expected, rtol=1e-13, atol=0)

    def test_barrier_shift_sign_and_curvature(self):
        s = [0, 0.2, 1.4, 4.1, 7.5, 22, np.inf]
        h = 0.001
        for side in ("lower", "upper"):
            with self.subTest(side=side):

                def shifted(delta, side=side):
                    return brownian_exit(s, 1.2 + delta, 1.9 - delta, side)[0]

                p, d1, d2 = brownian_exit(s, 1.2, 1.9, side)
                f1 = (shifted(-2 * h) - 8 * shifted(-h) + 8 * shifted(h) - shifted(2 * h)) / (
                    12 * h
                )
                f2 = (
                    -shifted(-2 * h)
                    + 16 * shifted(-h)
                    - 30 * p
                    + 16 * shifted(h)
                    - shifted(2 * h)
                ) / (12 * h * h)
                np.testing.assert_allclose(d1, f1, atol=1e-10, rtol=0)
                np.testing.assert_allclose(d2, f2, atol=2e-9, rtol=0)

    def test_reflection_and_brownian_scaling(self):
        s = np.array([0.0, 0.1, 1.3, 3.4, 19.0])
        p, d1, d2 = brownian_exit(s, 1.2, 1.9)
        reflected = brownian_exit(4 * s, 3.8, 2.4, "upper")
        np.testing.assert_allclose(reflected, [p, -0.5 * d1, 0.25 * d2], atol=1e-15, rtol=0)

    def test_rejects_invalid_arguments(self):
        for edges in (
            [],
            [0],
            1,
            [[0, 1]],
            [-1, 0],
            [1, 1],
            [1, 0],
            [0, np.nan],
            [np.inf, np.inf],
            [0, np.inf, 3],
        ):
            with self.subTest(edges=edges), self.assertRaises(ValueError):
                brownian_exit(edges, 1, 2)
        for bad in (0, -1.0, np.nan, np.inf, [1]):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    brownian_exit([0, 1], bad, 1)
                with self.assertRaises(ValueError):
                    brownian_exit([0, 1], 1, bad)
        with self.assertRaises(ValueError):
            brownian_exit([0, 1], 1, 2, "both")
