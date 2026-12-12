"""Check finite-bin responses against independent integrals and barrier shifts."""

import math
import unittest

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad

from excursion_bias.theory import predictions


def _reference_mass(edges, barrier, model):
    """Integrate the density directly in S without using the analytic primitive."""

    def density(s):
        height_pdf = math.exp(-(barrier**2) / (2 * s)) / math.sqrt(2 * math.pi * s)
        if model == "sharp-k":
            return height_pdf * barrier / s
        mean = barrier / (2 * s)
        sigma = math.sqrt(5 / (4 * s))
        z = mean / sigma
        positive_mean = mean * math.erfc(-z / math.sqrt(2)) / 2 + sigma * math.exp(
            -0.5 * z**2
        ) / math.sqrt(2 * math.pi)
        return height_pdf * positive_mean

    count = np.array([quad(density, 0, s, epsabs=1e-13, epsrel=1e-13)[0] for s in edges])
    if model == "hertz":
        return -np.diff(np.exp(-count))
    return np.diff(count)


class TheoryTests(unittest.TestCase):
    models = ("sharp-k", "upcrossing", "hertz")

    def test_barrier_responses_against_integrated_shifted_mass(self):
        edges = [0.25, 0.65, 1.3, 3.7, 10.0, 40.0]
        barrier = 1.686
        h = 0.0002
        for model in self.models:
            with self.subTest(model=model):
                mass, b1, b2 = predictions(edges, barrier, model)
                minus, center, plus = (
                    _reference_mass(edges, barrier + shift, model) for shift in (-h, 0, h)
                )
                assert_allclose(mass, center, rtol=2e-12)
                assert_allclose(b1, (minus - plus) / (2 * h * center), atol=2e-7)
                second = (minus - 2 * center + plus) / (h**2 * center)
                assert_allclose(b2, second, atol=1e-6)

    def test_sharp_k_reflection_and_narrow_bin_limit(self):
        barrier = 1.4
        edges = np.array([0.1, 0.9, 5.0, 100.0])
        cumulative = [math.erfc(barrier / math.sqrt(2 * s)) for s in edges]
        mass, _, _ = predictions(edges, barrier, "sharp-k")
        assert_allclose(mass, np.diff(cumulative), rtol=1e-13)
        for s in [0.5, 2.0, 5.0]:
            nu2 = barrier**2 / s
            _, b1, b2 = predictions([s - 1e-5, s + 1e-5], barrier, "sharp-k")
            assert_allclose(b1, (nu2 - 1) / barrier, atol=1e-8)
            assert_allclose(b2, nu2 * (nu2 - 3) / barrier**2, atol=1e-8)

    def test_mass_weighted_responses_combine_across_bins(self):
        for model in self.models:
            with self.subTest(model=model):
                mass, b1, b2 = predictions([0.2, 0.6, 2.5, 9], 1.686, model)
                total, first, second = predictions([0.2, 9], 1.686, model)
                assert_allclose(total, mass.sum())
                assert_allclose(first, np.average(b1, weights=mass))
                assert_allclose(second, np.average(b2, weights=mass))

    def test_counts_are_distinct_from_probabilities(self):
        edges = [1e-4, 1e5]
        count = predictions(edges, 1.0, "upcrossing")[0]
        probability = predictions(edges, 1.0, "hertz")[0]
        self.assertGreater(count[0], 1)
        assert_allclose(probability, 1 - np.exp(-count))

    def test_rare_bins_and_underflow(self):
        for model in self.models:
            with self.subTest(model=model):
                mass, b1, b2 = predictions([1e-8, 1e-6, 0.01], 1.0, model)
                self.assertEqual(mass[0], 0)
                self.assertTrue(np.isnan([b1[0], b2[0]]).all())
                self.assertGreater(mass[1], 0)
                self.assertTrue(np.isfinite([b1[1], b2[1]]).all())

    def test_invalid_inputs(self):
        for edges in ([], [1], [0, 1], [1, 1], [2, 1], [1, np.inf], [[1, 2]]):
            with self.subTest(edges=edges), self.assertRaises(ValueError):
                predictions(edges, 1.0, "sharp-k")
        for barrier in (0, -1, np.nan, np.inf, [1]):
            with self.subTest(barrier=barrier), self.assertRaises(ValueError):
                predictions([1, 2], barrier, "sharp-k")
        with self.assertRaises(ValueError):
            predictions([1, 2], 1.0, "unknown")
