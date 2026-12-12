"""Validate the fixed replication design independently of its observed signs."""

import tempfile
import unittest
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.special import ndtr

from excursion_bias import confirm, ratio_bounds, void_confirm
from validation import replicate

ROOT = Path(__file__).resolve().parents[1] / "results" / "replication"


class ReplicationTests(unittest.TestCase):
    def test_meshes_match_the_monitoring_allowances(self):
        assert_array_equal(replicate.mesh("halo"), confirm.mesh()[0])
        assert_array_equal(replicate.mesh("void"), void_confirm.mesh())
        self.assertEqual(replicate.SIZE, 32768)
        self.assertEqual(replicate.RUNS, {"halo": (128, 0xE8045FE1), "void": (64, 0xE8045FE2)})

    def test_innovation_matrix_recovers_dense_covariance(self):
        grid = np.array([0.055, 0.05501, 0.1, 0.7, 1, 1.5, 20])
        n = 2 * len(grid) - 1
        basis = iter(np.eye(n))

        class UnitInputs:
            def standard_normal(self, shape):
                return next(basis) if shape == n else np.stack([next(basis), next(basis)])

        factor = np.stack(list(replicate.paths(grid, n, UnitInputs())))
        a = np.minimum.outer(grid, grid)
        b = np.maximum.outer(grid, grid)
        target = a * (5 - (a / b) ** 2) / 4
        assert_allclose(factor @ factor.T + 5 * grid[0] / 6, target, atol=2e-14, rtol=1e-14)

    def test_normal_derivatives_against_translating_the_cut(self):
        v = 0.055 * 5 / 6
        limit = np.array([-1, -0.2, 0, 0.3, 1])
        h = 0.0003
        y = ndtr((limit - h * np.arange(-2, 3)[:, None]) / np.sqrt(v))
        p, d1, d2 = replicate.lower_tail(limit, v)
        assert_allclose(p, y[2])
        assert_allclose(d1, np.array([1, -8, 0, 8, -1]) @ y / (12 * h), atol=1e-10)
        assert_allclose(d2, np.array([-1, 16, -30, 16, -1]) @ y / (12 * h**2), atol=1e-8)

    def test_replication_cannot_overwrite_existing_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "new"
            root.mkdir()
            with self.assertRaises(FileExistsError):
                replicate.generate(root, 1)

    def test_first_held_out_batch_replays_on_both_meshes(self):
        for kind, filename in (("halo", "confirmation.csv"), ("void", "exits/check.csv")):
            seed = replicate.RUNS[kind][1]
            seq = np.random.SeedSequence(seed).spawn(1)[0]
            rows = replicate.batch(kind, seq)
            observed = np.concatenate([x.mean(1) for x in rows])
            expected = np.loadtxt(ROOT / filename, delimiter=",", skiprows=1, max_rows=1)
            assert_allclose(observed, expected[1:], atol=1e-12, rtol=1e-10)

    def test_recompute_ratio_and_mass_from_archived_rows(self):
        report = ratio_bounds.report(ROOT)
        for case in ("halo", "void", "turn"):
            with self.subTest(case=case):
                halo = case == "halo"
                data = np.loadtxt(
                    ROOT / ("confirmation.csv" if halo else "exits/check.csv"),
                    skiprows=1,
                    delimiter=",",
                )
                i = 4 if case == "turn" else 1
                row = report[case]
                assert_array_equal(data[:, 0], np.arange(128 if halo else 64))
                self.assertAlmostEqual(row["p"], data[:, i].mean())
                curvature = data[:, i + 2].mean()
                self.assertAlmostEqual(row["curvature"], curvature)
                self.assertLess(row["b2_lower"], curvature / row["p"])
                self.assertGreater(row["b2_upper"], curvature / row["p"])
