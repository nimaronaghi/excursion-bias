"""Tests of post hoc ratio bounds, including the split of the error budget."""

import math
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr

from excursion_bias import confidence, confirm, ratio_bounds, void_confirm
from excursion_bias.certificate import missed_cdf_bound

ROOT = Path(__file__).resolve().parents[1] / "results"


def _early_count(wall, start):
    """Independent quadrature of the unconditional crossing rate in peak height."""

    def phi(x):
        return math.exp(-0.5 * x * x) / math.sqrt(2 * math.pi)

    def rate(x):
        h = x / math.sqrt(5)
        return phi(x) * (ndtr(h) + phi(h) / h)

    return quad(rate, wall / math.sqrt(start), math.inf, epsabs=1e-19)[0]


class RatioBoundsTests(unittest.TestCase):
    def test_division_handles_both_signs_and_unresolved_denominators(self):
        divide = ratio_bounds.ratio_interval
        for numerator, expected in (
            ((1, 3), (2, 12)),
            ((-3, -1), (-12, -2)),
            ((-2, 3), (-8, 12)),
        ):
            self.assertEqual(divide(numerator, (0.25, 0.5)), expected)
        self.assertEqual(divide((1, 2), (0, 0.5)), (-math.inf, math.inf))
        for bad in ((-0.1, 1), (0.4, 0.3), (0.3, 1.2), (0.2, math.nan)):
            with self.assertRaises(ValueError):
                divide((1, 3), bad)

    def test_probability_corrections_from_cumulative_count_bound(self):
        # D(s) measured after the anchor is the raw cumulative count deficit at s
        # less the one at a. These reference grids never reach the clipping cap.
        grid, indices = confirm.mesh()
        missing = missed_cdf_bound(grid, 1.686)
        q = _early_count(1.686, grid[0])
        expected = (missing[0] - missing[indices[1]] - q, missing[-1] - missing[0] + q)
        np.testing.assert_allclose(
            ratio_bounds.probability_corrections("halo"), expected, rtol=0, atol=1e-14
        )

        grid = void_confirm.mesh()
        lower = missed_cdf_bound(grid, 2.81)
        for case, wall in (("void", 1.686), ("turn", 1.06)):
            upper = missed_cdf_bound(grid, wall)
            q = _early_count(2.81, grid[0]) + _early_count(wall, grid[0])
            expected = (upper[0] - upper[-1] - q, lower[-1] - lower[0] + q)
            np.testing.assert_allclose(
                ratio_bounds.probability_corrections(case), expected, rtol=0, atol=1e-14
            )

    def test_separate_twelve_tail_budget_and_normalized_results(self):
        original = confidence.report(ROOT)
        result = ratio_bounds.report(ROOT)
        expected = {
            "halo": (-0.1416711253, -0.0247903115),
            "void": (0.0012693122, 0.0583708599),
            "turn": (-0.1464589386, -0.0445710518),
        }
        self.assertEqual(set(result), set(expected))
        for case, row in result.items():
            with self.subTest(case=case):
                raw = original[case]
                n = raw["n"]
                q = math.sqrt(math.log(240) / (2 * n))
                r = math.sqrt(2 * raw["variance"] * math.log(480) / n)
                r += 7 * raw["width"] * math.log(480) / (3 * (n - 1))
                self.assertAlmostEqual(row["p_radius"], q, places=14)
                self.assertAlmostEqual(row["curvature_radius"], r, places=14)
                self.assertGreater(row["p_lower"], 0)
                self.assertLess(row["curvature_lower"], raw["lower"])
                self.assertGreater(row["curvature_upper"], raw["upper"])
                np.testing.assert_allclose(
                    [row["b2_lower"], row["b2_upper"]], expected[case], atol=1e-9, rtol=0
                )

    def test_invalid_batch_probabilities_are_rejected_before_averaging(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "exits").mkdir()
            for name in ("confirmation.csv", "exits/check.csv", "path-moments.csv"):
                shutil.copyfile(ROOT / name, root / name)
            for name, column, value in (
                ("confirmation.csv", 1, "nan"),
                ("confirmation.csv", 1, "-0.01"),
                ("exits/check.csv", 1, "1.2"),
                ("exits/check.csv", 4, "0.9"),  # Turnaround cannot exceed collapse.
            ):
                lines = (ROOT / name).read_text().splitlines()
                fields = lines[1].split(",")
                fields[column] = value
                lines[1] = ",".join(fields)
                (root / name).write_text("\n".join(lines) + "\n")
                with self.subTest(name=name, value=value), self.assertRaises(ValueError):
                    ratio_bounds.report(root)
                shutil.copyfile(ROOT / name, root / name)
