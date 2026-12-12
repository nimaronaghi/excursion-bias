"""Check competing-hit order, curvature allowances and independent-batch summaries."""

import io
import unittest
from itertools import pairwise, product
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad, quad_vec
from scipy.special import ndtr, ndtri

from excursion_bias.bounds import count_curvature, count_deficit
from excursion_bias.exits import DEPTH, HEIGHT
from excursion_bias.theory import _rice
from excursion_bias.void_bound import allowance, early_allowance, report
from excursion_bias.void_confirm import BATCHES, mesh


def _indicator(path):
    return int(next((state for state in path if state), 0) == -1)


def _entries(path, side):
    return sum(y == side and x != side for x, y in pairwise(path))


def _curvature_by_shifts(grid, wall):
    h = 0.01
    a, b, c, d, e = [count_deficit(grid, wall + j * h) for j in range(-2, 3)]
    return (-a + 16 * b - 30 * c + 16 * d - e) / (12 * h**2)


def _deficit_by_quadrature(grid, wall):
    """Integrate the rate and conditional Gaussian transitions, including d²/dB²."""
    gamma = 1 / np.sqrt(5)

    def phi(x):
        return np.exp(-(x**2) / 2) / np.sqrt(2 * np.pi)

    def rate(log_s):
        s = np.exp(log_s)
        x = wall / np.sqrt(s)
        g = x * ndtr(gamma * x) + phi(gamma * x) / gamma
        second = (x**2 - 1) * g - 2 * x * ndtr(gamma * x) + gamma * phi(gamma * x)
        return 0.5 * phi(x) * np.array([g, second / s])

    total, _ = quad_vec(rate, np.log(grid[0]), np.log(grid[-1]), epsrel=1e-13)
    # For each step condition on the later standardized height y = k + sd*t.
    # Factoring 1-rho avoids cancellation on the dense confirmation mesh.
    root = np.sqrt(grid[:-1] / grid[1:])
    gap = (1 - root) ** 2 * (root**3 + 2 * root**2 + 3 * root + 4) / 4
    rho = 1 - gap
    sd = np.sqrt(gap * (2 - gap))
    k = wall / np.sqrt(grid[1:])
    offset = k * ((1 - root) / root + gap) / sd
    dy, dz = k / wall, offset / wall
    # On this mesh the conditional argument is below -30 at t=36.
    nodes, weights = leggauss(100)
    for t, w in zip(18 * (nodes + 1), 18 * weights):
        y, z = k + sd * t, offset - rho * t
        second = (y * y - 1) * dy**2 * ndtr(z) - (2 * y * dy * dz + z * dz**2) * phi(z)
        total -= w * (sd * phi(y) * [ndtr(z), second]).sum(axis=1)
    return total


def _example(n=BATCHES):
    # Deterministic data for testing I/O and error propagation without a run.
    rows = ["batch,void_p,void_d1,void_d2,turn_p,turn_d1,turn_d2"]
    rows.extend(f"{i},0.4,0,{i / 1000},0.3,0,{-i / 1000}" for i in range(n))
    return "\n".join(rows)


class VoidBoundTests(unittest.TestCase):
    def test_full_mesh_against_independent_quadrature(self):
        grid = mesh()
        for wall in (HEIGHT, DEPTH, 1.06):
            with self.subTest(wall=wall):
                expected = _deficit_by_quadrature(grid, wall)
                actual = count_deficit(grid, wall), count_curvature(grid, wall)
                np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-12)

    def test_every_seven_state_history_including_initial_exits(self):
        # The three symbols mean below, inside and above. Opposite-side
        # transitions may happen within one sampled interval.
        discrepancies = set()
        for fine in product((-1, 0, 1), repeat=7):
            coarse = fine[::3]
            error = _indicator(fine) - _indicator(coarse)
            discrepancies.add(error)
            lower = _entries(fine, -1) - _entries(coarse, -1)
            upper = _entries(fine, 1) - _entries(coarse, 1)
            self.assertGreaterEqual(error, -upper)
            self.assertLessEqual(error, lower)
            if fine[0]:
                self.assertEqual(error, 0)
            for z2 in (0, 0.5, 1, 5):
                scored = (z2 - 1) * error
                self.assertLessEqual(scored, z2 * lower + upper)
                self.assertGreaterEqual(scored, -z2 * upper - lower)
        self.assertEqual(discrepancies, {-1, 0, 1})

    def test_monitoring_bound_with_independent_wall_derivatives(self):
        grid = mesh()
        self.assertEqual((len(grid), grid[0], grid[-1]), (6401, 0.055, 20))
        for height in (HEIGHT, 1.06):
            with self.subTest(height=height):
                results = allowance(height)
                common = (count_deficit(grid, DEPTH) + count_deficit(grid, height)) / (
                    5 * grid[0] / 6
                )
                expected = [
                    -common - _curvature_by_shifts(grid, height),
                    common + _curvature_by_shifts(grid, DEPTH),
                ]
                np.testing.assert_allclose(
                    [results["monitor_low"], results["monitor_high"]],
                    expected,
                    rtol=0,
                    atol=1e-9,
                )

    def test_early_history_by_direct_normal_tail_integration(self):
        start = mesh()[0]
        for height in (HEIGHT, 1.06):
            with self.subTest(height=height):
                total = 0.0
                for stop in (start, start / 2, start / 4):
                    q = _rice(np.array([DEPTH, height]) / np.sqrt(stop))[0].sum()
                    threshold = -ndtri(q / 2)
                    positive, _ = quad(
                        lambda x: (x * x - 1) * np.exp(-x * x / 2) / np.sqrt(2 * np.pi),
                        threshold,
                        np.inf,
                        epsabs=1e-110,
                        epsrel=1e-12,
                    )
                    total += (2 * positive + q) / (5 * stop / 12)
                actual = early_allowance(start, DEPTH, height)
                self.assertGreaterEqual(actual, total * (1 - 1e-12))
                self.assertLess(actual - total, 2e-14)
        with self.assertRaises(ValueError):
            early_allowance(1.0, DEPTH, 1.06)

    def test_published_horizon_check_after_both_allowances(self):
        path = Path(__file__).resolve().parents[1] / "results" / "exits" / "check.csv"
        results = report(path)
        self.assertGreater(results["void"]["lower_with_3se"], 0)
        self.assertLess(results["turn"]["upper_with_3se"], 0)
        for name, lo, hi in (
            ("void", 0.00090619, 0.01795458),
            ("turn", -0.04054699, -0.01316605),
        ):
            self.assertAlmostEqual(results[name]["lower_with_3se"], lo, places=7)
            self.assertAlmostEqual(results[name]["upper_with_3se"], hi, places=7)

    def test_three_se_propagation_and_input_validation(self):
        results = report(io.StringIO(_example()))
        error = np.arange(BATCHES) / 1000
        margin = 3 * error.std(ddof=1) / np.sqrt(BATCHES)
        for case, sign in (("void", 1), ("turn", -1)):
            r = results[case]
            center = sign * error.mean()
            self.assertAlmostEqual(r["p_second"], center)
            self.assertAlmostEqual(
                r["lower_with_3se"], center - margin + r["monitor_low"] - r["early"]
            )
            self.assertAlmostEqual(
                r["upper_with_3se"], center + margin + r["monitor_high"] + r["early"]
            )
        for invalid in (
            _example(BATCHES - 1),
            _example().replace("\n1,", "\n0,", 1),
            _example().replace("0.4,", "nan,", 1),
            _example().replace("0.4,", "1.2,", 1),
            _example().replace("void_d2", "other"),
        ):
            with self.assertRaises(ValueError):
                report(io.StringIO(invalid))
