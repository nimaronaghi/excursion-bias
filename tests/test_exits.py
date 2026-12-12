"""Check competing exits against direct walks at fixed Gaussian intercepts."""

import unittest
from itertools import pairwise
from unittest.mock import Mock, patch

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.integrate import quad_vec

from excursion_bias import exits


def _partition(path, depth, height):
    """Every intercept strictly between two cut points gives the same first exit."""
    cuts = np.unique(np.r_[-np.inf, -depth - path, height - path, np.inf])
    for left, right in pairwise(cuts):
        if np.isneginf(left):
            a = right - 1
        elif np.isposinf(right):
            a = left + 1
        else:
            a = (left + right) / 2
        for i, value in enumerate(path + a):
            if value <= -depth:
                yield left, right, a, "lower", i
                break
            if value >= height:
                yield left, right, a, "upper", i
                break
        else:
            yield left, right, a, "inside", None


def _direct_moments(paths, depth, height, stride, sd, side="lower"):
    """Integrate the Gaussian density and its two location scores over each hit."""

    def density(a):
        z = a / sd
        pdf = np.exp(-0.5 * z**2) / (sd * np.sqrt(2 * np.pi))
        return pdf * np.array([1, z / sd, (z**2 - 1) / sd**2])

    result = np.zeros((3, 3))
    for path in paths:
        for left, right, _, label, i in _partition(path[::stride], depth, height):
            if label == side:
                # Test paths have four steps per bin. The anchor belongs to bin zero.
                column = np.searchsorted([4, 8, 12], i * stride)
                result[:, column] += quad_vec(density, left, right, epsabs=1e-13)[0]
    return result / len(paths)


class ExitTests(unittest.TestCase):
    def test_interval_partition_and_absorption_in_both_directions(self):
        paths = np.array(
            [
                [0, 0.5, -0.5, -3, 4],
                [0, -0.5, 0.25, 3, -4],
                [0.5, 0.25, -0.125, 0.25, 0.0625],
            ]
        )
        state = exits.ExitInterval(len(paths), depth=1.5, height=0.75)
        for n, row in enumerate(paths.T, start=1):
            state.update(row)
            for k, path in enumerate(paths[:, :n]):
                lo, hi = state.lower[k], state.upper[k]
                self.assertLessEqual(lo, hi)
                for left, right, a, label, _ in _partition(path, 1.5, 0.75):
                    with self.subTest(path=k, nodes=n, interval=(left, right)):
                        self.assertEqual(a <= lo, label == "lower")
                        self.assertEqual(a >= hi, label == "upper")
            if n >= 4:
                # The last survivors leave via opposite walls on the two paths.
                # A subsequent jump across both walls cannot reassign those exits.
                assert_array_equal(state.lower[:2], [0.25, -1])
                assert_array_equal(state.upper[:2], [0.25, -1])

    def test_batch_against_quadrature_and_direct_repeat_counts(self):
        d = exits.DEPTH
        # Rows are full walks, including the chosen intercept. The first touches
        # both -d and zero exactly. The second hits the upper wall before -d.
        walks = np.array(
            [
                [-d, -1, -1, -1, -1, 0, -1, -1, -d, 0, -3, -3, -3],
                [0, exits.HEIGHT, 0, -1, -3, -1, -0.01, -1, -3, 0, -1, -1, -3],
                [0, 0, -1, -3, 2, 2, 2, 2, 2, 2, 2, 2, 2],
                [0, 0, 0, 0, 0, 0, 0, -1, -3, -2, -1, -3, -3],
                [0, 0, 0, 0, 0, 0, 0, 0, -2.6, 0, -2.6, 0, -2.6],
            ]
        )
        rng = Mock()
        intercept = np.array([0, 0, 0.25, -0.25, 0.4])
        rng.normal.return_value = intercept
        paths = walks - intercept[:, None]
        states = ((row, None) for row in paths.T)
        anchor = 0.3
        sd = np.sqrt(5 * anchor / 6)
        with (
            patch.object(exits, "EDGES", np.array([0, 0.5, 1, 1.5])),
            patch.object(exits, "residual_walk", return_value=states),
        ):
            moments, counts = exits.correlated_batch(len(paths), rng, anchor=anchor, step=1)
        rng.normal.assert_called_once_with(0, sd, len(paths))
        expected = {
            "halo": [2, 0, 0],
            "lower": [3, 1, 0],
            "void": [2, 1, 0],
            "repeat": [0, 1, 1],
        }
        for name, observed in zip(exits.CHANNELS, counts, strict=True):
            assert_array_equal(observed, expected[name], err_msg=name)

        references = {
            "halo": _direct_moments(paths, np.inf, exits.HEIGHT, 1, sd, "upper"),
            "lower": _direct_moments(paths, d, np.inf, 1, sd),
        }
        for name, depth, height, stride in exits.WALLS:
            references[name] = _direct_moments(paths, depth, height, stride, sd)
        for name, observed in zip(exits.CASES, moments, strict=True):
            assert_allclose(observed, references[name], atol=2e-13, rtol=2e-12, err_msg=name)

    def test_anchor_must_precede_first_reporting_edge(self):
        for a in (0, exits.EDGES[1], np.nan):
            with self.subTest(anchor=a), self.assertRaises(ValueError):
                exits.correlated_batch(2, np.random.default_rng(42), anchor=a)
