"""Checks of the standalone dense solver and its published shift means."""

import tempfile
import unittest
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.special import ndtr

from validation import dense

ARCHIVE = Path(__file__).resolve().parents[1] / "results" / "validation" / "dense.csv"


def enumerate_intervals(grid, path):
    """Integrate the direct event indicator over all intercept intervals."""
    cuts = np.unique(np.r_[-np.inf, 1.686 - path, 1.06 - path, -2.81 - path, np.inf])
    out = np.zeros((3, 5))
    for lo, hi in pairwise(cuts):
        if lo == -np.inf:
            x = hi - 1
        elif hi == np.inf:
            x = lo + 1
        else:
            x = (lo + hi) / 2
        y = path + x

        def first(mask):
            return next(iter(grid[mask]), np.inf)

        high = first(y >= 1.686)
        low = first(y <= -2.81)
        flags = np.array([1 < high <= 1.5, low < high, low < first(y >= 1.06)])
        cdf = ndtr((np.array([lo, hi])[:, None] - dense.SHIFTS) / np.sqrt(dense.VARIANCE))
        out += flags[:, None] * (cdf[1] - cdf[0])
    return out


class DenseTests(unittest.TestCase):
    def test_covariance_and_endpoints(self):
        grid, factor = dense.factor()
        self.assertEqual(len(grid), 129)
        assert_array_equal(grid[np.searchsorted(grid, [1, 1.5])], [1, 1.5])
        self.assertEqual((grid[0], grid[-1]), (0.0625, 20))
        small = np.minimum.outer(grid, grid)
        large = np.maximum.outer(grid, grid)
        target = small * (5 - (small / large) ** 2) / 4
        assert_allclose(factor @ factor.T + dense.VARIANCE, target, rtol=3e-14)

    def test_union_of_half_lines_against_explicit_first_events(self):
        grid = np.array([0.0625, 1, 1.5, 20])
        for path in np.array(
            [
                [0.1, 1.53, 1.8, -3.1],
                [0.2, -2.7, 2.8, -4.2],
                [0.0, 1.2, -2.8, 0.6],
                [-0.2, -1.8, -2.7, -3.0],
            ]
        ):
            reference = enumerate_intervals(grid, path)
            assert_allclose(dense.probabilities(grid, path[:, None]), reference, atol=4e-16)

    def test_small_replay_and_invalid_record(self):
        with (
            tempfile.TemporaryDirectory() as temp,
            patch.object(dense, "BATCHES", 4),
            patch.object(dense, "SIZE", 256),
        ):
            a, b = Path(temp) / "a.csv", Path(temp) / "b.csv"
            for path in (a, b):
                dense.generate(path)
            self.assertEqual(a.read_bytes(), b.read_bytes())
            with self.assertRaises(FileExistsError):
                dense.generate(a)
            rows = dense.read(a)
            self.assertEqual(rows.shape, (4, 3, 5))
            self.assertTrue(np.all(np.isfinite(dense.summarize(rows))))
            lines = b.read_text().splitlines()
            for bad in (lines[:-1], lines + lines[1:2], [lines[0], *lines[2:]]):
                b.write_text("\n".join(bad))
                with self.assertRaises(ValueError):
                    dense.read(b)
            for value in ("nan", "1.1", "-0.2"):
                lines[1] = "0,halo," + ",".join([value] * 5)
                b.write_text("\n".join(lines))
                with self.assertRaises(ValueError):
                    dense.read(b)

    def test_stencil_and_paired_ratio_error(self):
        z = dense.SHIFTS
        baseline = np.array([0.2, 0.4, 0.3])[:, None, None]
        curvature = np.array([1.0, -1.0, 2.0])[:, None, None]
        y = baseline + 0.1 * z + curvature * z**2 / 2 + 5 * z**4
        p, b, se, narrow = dense.summarize(y)[0]
        self.assertAlmostEqual(p, 0.3)
        self.assertAlmostEqual(b, 2 / 0.9)
        gradient = np.array([-b / p, 1 / p])
        cov = np.cov(np.stack((baseline.ravel(), curvature.ravel()))) / len(y)
        self.assertAlmostEqual(se, np.sqrt(gradient @ cov @ gradient))
        self.assertAlmostEqual(narrow - b, 10 * dense.STEP**2 / p)

    def test_archived_dense_check(self):
        p, b, se, narrow = dense.summarize(dense.read(ARCHIVE)).T
        assert_allclose(p, [0.04506123, 0.31718080, 0.28190877], atol=1e-8)
        assert_allclose(b, [-0.08449586, 0.03080402, -0.09329025], atol=1e-8)
        assert_allclose(se, [0.02172391, 0.00295293, 0.00331336], atol=1e-8)
        assert_allclose(narrow, b, atol=1.1e-6, rtol=0)
