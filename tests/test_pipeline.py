import csv
import tempfile
import unittest
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.special import ndtr

from excursion_bias.analyze import analyze, ratio
from excursion_bias.estimators import integrated, projection
from excursion_bias.legacy import calibration
from excursion_bias.simulate import Settings, run
from excursion_bias.walks import monitoring_grid, record_maxima


class PipelineTests(unittest.TestCase):
    def test_shared_maximum_gives_zero_hit_and_tail_is_resolved(self):
        maxima = np.array([[-10.0], [-10.0], [-9.0]])
        p, d1, d2 = integrated(maxima, 0.0, 1.0)
        for arr in p, d1, d2:
            self.assertEqual(arr[0, 0], 0)
        self.assertGreater(p[1, 0], 0)
        assert_allclose(p[1, 0], ndtr(-9) - ndtr(-10), atol=0)

    def test_analytic_derivatives_are_for_a_rigid_shift(self):
        m = np.array([[0.1, -1], [1.0, 0.1], [1.9, 4.0]])
        b, h = 1.686, 1e-4
        p, d, d2 = integrated(m, b, 0.35)
        up, down = [integrated(m + x, b, 0.35)[0] for x in [h, -h]]
        assert_allclose((up - down) / (2 * h), d, atol=1e-8)
        assert_allclose((up + down - 2 * p) / h**2, d2, atol=8e-8)

    def test_nested_monitoring_includes_each_edge(self):
        edges = [0.0625, 0.5, 1.5, 7]
        grid, indices = monitoring_grid(edges, 0.05)
        assert_array_equal(grid[indices], edges)
        self.assertLessEqual(np.diff(np.log(grid)).max(), 0.05000001)
        m, _ = record_maxima(grid, indices, 300, np.random.default_rng(16))
        self.assertTrue(np.all(np.diff(m, axis=1) >= 0))
        self.assertTrue(np.all(np.diff(m, axis=0) <= 0))
        self.assertTrue(np.any(m[0] > m[-1]))

    def test_wrong_inputs_fail(self):
        for grid in ([0, 1], [1, 1], [1, np.inf], [np.nan], [3, 1]):
            with self.assertRaises(ValueError):
                monitoring_grid(grid, 0.1)
        for env in (0.0, -1.0, 0.2):
            with self.assertRaises(ValueError):
                projection(0.125, env)
        with self.assertRaises(ValueError):
            ratio(np.ones((2, 1)), np.zeros((2, 1)))
        with self.assertRaises(ValueError):
            Settings(batches=1)

    def test_paired_delta_method(self):
        num = np.array([[3.0], [5.0], [13.0]])
        den = np.array([[2.0], [1.0], [4.0]])
        est = ratio(num, den)
        assert_allclose(est.value, [3])
        assert_allclose(est.influence[:, 0], np.array([-3, 2, 1]) * 3 / 7)
        assert_allclose(est.se, [np.sqrt(7 / 3) * 3 / 7])
        assert_allclose(est.minus(est).se, 0)

    def test_six_interval_gain(self):
        gain = calibration()
        self.assertAlmostEqual(gain["midpoint_exact_weights"], 0.922721895675)
        self.assertAlmostEqual(gain["midpoint_archived_weights"], 0.929604899115)
        self.assertAlmostEqual(gain["conditional_mean_exact_weights"], 1)

    def test_replay_covariance_and_reject_incomplete_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg = Settings(size=2048, batches=4, step=0.08)
            one, two = Path(tmp) / "one", Path(tmp) / "two"
            run(cfg, one)
            run(cfg, two)
            with self.assertRaises(FileExistsError):
                run(cfg, one)
            a = analyze(one)
            path = one / "batches.csv"
            self.assertEqual(path.read_bytes(), (two / "batches.csv").read_bytes())
            self.assertTrue(np.all(np.diff(a["cdf"]) > 0))
            self.assertLess(a["cdf"][-1], 1)
            cov = np.loadtxt(one / "covariance.csv", delimiter=",", skiprows=1)
            wanted = np.concatenate([a[k + "_se"] ** 2 for k in ("p", "b1", "b2")])
            assert_allclose(np.diag(cov), wanted)
            assert_allclose(cov, cov.T, atol=1e-14)
            with path.open(encoding="utf8") as f:
                first = next(csv.reader(f))
            path.write_text(
                ",".join(first) + "\n" + ",".join(["0"] * len(first)), encoding="utf8"
            )
            with self.assertRaisesRegex(ValueError, "Incomplete"):
                analyze(one)
