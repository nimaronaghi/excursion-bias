"""Independent checks of the monitoring bound by numerical quadrature."""

import math
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr

from excursion_bias.certificate import missed_cdf_bound


def _pdf(x):
    return math.exp(-0.5 * x * x) / math.sqrt(2 * math.pi)


def _count_deficit(s, barrier, window):
    """Integrate the upcrossing rate and conditional normal probabilities."""
    gamma = 1 / math.sqrt(5 if window == "tophat" else 2)
    nu = barrier / np.sqrt(s)

    def rate(x):
        return _pdf(x) * (ndtr(gamma * x) + _pdf(gamma * x) / (gamma * x))

    def next_above_previous_below(y, h, rho, residual_sd):
        return _pdf(y) * ndtr((h - rho * y) / residual_sd)

    continuous = [quad(rate, x, np.inf, epsabs=1e-13, epsrel=1e-13)[0] for x in nu]
    sampled = [ndtr(-nu[0])]
    for i in range(1, len(s)):
        r = s[i - 1] / s[i]
        rho = (
            math.sqrt(r) * (5 - r**2) / 4
            if window == "tophat"
            else math.sqrt(2 * r / (1 + r**2))
        )
        residual_sd = math.sqrt(1 - rho**2)
        p, _ = quad(
            next_above_previous_below,
            nu[i],
            np.inf,
            args=(nu[i - 1], rho, residual_sd),
            epsabs=1e-13,
            epsrel=1e-13,
        )
        sampled.append(p)
    return continuous - np.cumsum(sampled)


class CertificateTests(unittest.TestCase):
    def test_against_quadrature(self):
        nodes = np.array([0.4, 0.57, 1.3, 2.25, 2.38, 5.1, 9.0])
        for window in ("tophat", "gaussian"):
            with self.subTest(window=window):
                actual = missed_cdf_bound(nodes, 1.686, window=window)
                expected = _count_deficit(nodes, 1.686, window)
                np.testing.assert_allclose(actual, expected, atol=2e-13, rtol=0)

    def test_nested_grids_and_scale_invariance(self):
        s = np.geomspace(0.01, 10, 1025)
        for window in ("tophat", "gaussian"):
            with self.subTest(window=window):
                fine = missed_cdf_bound(s, 1.686, window=window)
                coarse = missed_cdf_bound(s[::8], 1.686, window=window)
                self.assertTrue(np.all(fine[::8] <= coarse + 1e-13))
                self.assertLess(fine[-1], coarse[-1])
                self.assertGreater(fine[-1], 0)
                scaled = missed_cdf_bound(4 * s, 2 * 1.686, window=window)
                np.testing.assert_allclose(fine, scaled, rtol=0, atol=1e-13)

    def test_single_node_and_nearly_coincident_pair(self):
        for window in ("tophat", "gaussian"):
            with self.subTest(window=window):
                one = missed_cdf_bound([3.0], 1.2, window=window)
                pair = missed_cdf_bound([3.0, np.nextafter(3.0, 4)], 1.2, window=window)
                np.testing.assert_allclose(pair, np.repeat(one, 2), rtol=0, atol=1e-14)

    def test_invalid_inputs(self):
        for s in ([], [0], [-1], [1, 1], [3, 2], [np.nan], [np.inf], [[1]], 1.0):
            with self.subTest(s=s), self.assertRaises(ValueError):
                missed_cdf_bound(s, 1.686)
        for barrier in (0, -1, np.nan, np.inf, [1]):
            with self.subTest(barrier=barrier), self.assertRaises(ValueError):
                missed_cdf_bound([1], barrier)
        with self.assertRaises(ValueError):
            missed_cdf_bound([1], 1.0, window="sharp-k")
