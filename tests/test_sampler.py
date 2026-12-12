"""Check the Gaussian sampler and both orders of the first-hit estimator."""

import unittest

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad_vec
from scipy.special import ndtr, roots_hermitenorm, roots_legendre

from excursion_bias.estimators import projection, summarize
from excursion_bias.walks import (
    covariance,
    monitoring_grid,
    record_maxima,
    residual_walk,
)


def _pdf(x):
    return np.exp(-0.5 * x**2) / np.sqrt(2 * np.pi)


class _Basis:
    """Feed orthogonal innovations to recover the exact linear sampling map."""

    def __init__(self, dimension):
        self.rows = iter(np.eye(dimension)[1:])  # Row zero is the intercept.

    def normal(self, loc, scale, size):
        return loc + scale * next(self.rows)

    def standard_normal(self, shape):
        return np.stack([next(self.rows) for _ in range(shape[0])])


def _direct_moments(a, b, barrier, env):
    """Integrate the event delta(a) < B <= delta(b) in independent coordinates.

    For delta = L @ (x, y), the conditional mean of delta(env)/env is
    alpha*x + beta*y, with L @ (alpha, beta) equal to the cross-covariances.
    Its projected second Hermite score subtracts alpha² + beta². Integrate
    the truncated y moments analytically and the x moments by quadrature.
    """
    lower = np.linalg.cholesky(covariance([a, b]))
    cross = (5 - (env / np.array([a, b])) ** 2) / 4

    def tail(x):
        t = (barrier - lower[1, 0] * x) / lower[1, 1]
        p, density = ndtr(-t), _pdf(t)

        def scores(alpha, beta):
            first = alpha * x * p + beta * density
            second = alpha**2 * (x**2 - 1) * p + (2 * alpha * x + beta * t) * beta * density
            return first, second

        return _pdf(x) * np.array([p, *scores(*uniform), *scores(*environment)])

    uniform = np.linalg.solve(lower, np.ones(2))
    environment = np.linalg.solve(lower, cross)
    return quad_vec(tail, -np.inf, barrier / lower[0, 0], epsabs=1e-13)[0]


def _integrated_moments(a, b, barrier, env):
    """Average the production estimator over J(a) and the change in height.

    The intercept cancels from D = delta(b) - delta(a). Only D > 0 can
    contribute. Integrate D up to ten standard deviations with Legendre
    nodes and the remaining normal J(a) | D with Hermite nodes.
    """
    var_j = 3 * a / 8
    sd_d = np.sqrt(a + b - 2 * covariance([a, b])[0, 1])
    loading = (1 - (a / b) ** 2) * var_j / sd_d
    residual_sd = np.sqrt(var_j - loading**2)
    x, wx = roots_legendre(48)
    y, wy = roots_hermitenorm(16)
    keys = ("p", "d1", "d2", "env_d1", "env_d2")
    result = np.zeros(len(keys))
    for z, weight in zip(5 * (x + 1), 5 * wx):
        for j, w in zip(loading * z + residual_sd * y, wy):
            maxima = (2 * j / 3) + np.array([[0.0], [sd_d * z]])
            table = summarize(maxima, np.array([j]), np.zeros(1), a, barrier, env)
            result += weight * _pdf(z) * w * np.array([table[k][0] for k in keys])
    return result / np.sqrt(2 * np.pi)


class SamplerTests(unittest.TestCase):
    def test_whiten_against_dense_cholesky(self):
        for grid in ([0.1, 0.2, 0.9, 2.0, 20.0], np.geomspace(0.1, 4, 15)):
            with self.subTest(nodes=len(grid)):
                dimension = 2 * len(grid)
                basis = _Basis(dimension)
                heights = np.stack([h for h, _ in residual_walk(grid, dimension, basis)])
                heights[:, 0] += np.sqrt(5 * grid[0] / 6)
                lower = np.linalg.cholesky(covariance(grid))
                white = np.linalg.solve(lower, heights)
                assert_allclose(white @ white.T, np.eye(len(grid)), atol=1e-12, rtol=0)

    def test_first_hit_and_direct_environment_hermite_moments(self):
        a, b, barrier = 0.5, 1.7, 1.2
        for env in (0.004, 0.3, a):
            with self.subTest(environment=env):
                actual = _integrated_moments(a, b, barrier, env)
                expected = _direct_moments(a, b, barrier, env)
                assert_allclose(actual, expected, rtol=0, atol=2e-11)
        for env in (0, -0.1, a + 0.01, np.nan):
            with self.subTest(environment=env), self.assertRaises(ValueError):
                projection(a, env)

    def test_nested_record_maxima_match_stored_paths(self):
        edges = [0.125, 0.5, 1.1, 2.5]
        grid, indices = monitoring_grid(edges, 0.05, stride=4)
        assert_allclose(grid[indices], edges, atol=0, rtol=0)
        self.assertLessEqual(np.max(np.diff(np.log(grid))), 0.05 + 1e-14)
        values = list(residual_walk(grid, 16, np.random.default_rng(42)))
        paths = np.stack([h for h, _ in values])
        maxima, initial_j = record_maxima(grid, indices, 16, np.random.default_rng(42))
        assert_allclose(initial_j, values[0][1])
        for actual, stride in zip(maxima, (1, 2, 4)):
            expected = np.maximum.accumulate(paths[::stride], axis=0)[indices // stride]
            assert_allclose(actual, expected, atol=0, rtol=0)
