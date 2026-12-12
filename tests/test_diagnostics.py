"""Reproduce the added diagnostics and check their selection and pairing."""

import unittest
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from excursion_bias.exits import EDGES
from excursion_bias.walks import monitoring_grid, residual_walk
from validation import diagnostic_report as report
from validation import diagnostics as runs
from validation import stride_validate as stride

ROOT = Path(__file__).resolve().parents[1] / "results"


class DiagnosticTests(unittest.TestCase):
    def test_full_production_grid_projects_to_the_dense_covariance(self):
        # Feed each independent innovation its corresponding basis vector.
        # Keep all 637 nodes for the evolution, then extract the 160 coarse ones.
        grid, _ = monitoring_grid(np.r_[stride.ANCHOR, EDGES[1:]], 0.0125)
        size = 2 * len(grid) - 1
        inputs = iter(np.eye(size))

        class Basis:
            def normal(self, loc, sd, n):
                return loc + sd * next(inputs)

            def standard_normal(self, shape):
                return np.stack([next(inputs), next(inputs)])

        factor = np.stack(
            [x for i, (x, _) in enumerate(residual_walk(grid, size, Basis())) if i % 4 == 0]
        )
        coarse = grid[::4]
        self.assertEqual(len(coarse), 160)
        small = np.minimum.outer(coarse, coarse)
        large = np.maximum.outer(coarse, coarse)
        target = (5 * small - small**3 / large**2) / 4
        assert_allclose(
            factor @ factor.T + 5 * stride.ANCHOR / 6, target, rtol=2e-13, atol=4e-14
        )

    def test_stride_first_batch_matches_each_archive(self):
        for name, seed, count in (
            ("stride", stride.SEED, 256),
            ("stride-followup", stride.FOLLOWUP_SEED, 512),
        ):
            rows = stride.read(ROOT / f"validation/{name}.csv", count)
            replay = next(stride.generate(seed, 1))
            assert_allclose(rows[0], replay, atol=2e-9, rtol=1e-8)

    def test_repeat_bridge_and_scan_first_batch(self):
        for name in ("bridge", "scan"):
            _, seed = runs.PLANS[name]
            row = report.data(ROOT / f"diagnostics/{name}.csv")
            first = row[row["batch"] == 0]
            result = runs.batch((name, np.random.SeedSequence(seed).spawn(1)[0], runs.SIZE))
            if name == "bridge":
                assert_array_equal(list(first[0])[1:], result[0])
            else:
                self.assertEqual(len(first), 2 * len(runs.HORIZONS) + len(runs.HALO_EDGES) - 1)
                for a, b in zip(first, result, strict=True):
                    self.assertEqual(a["case"], b[0])
                    assert_allclose(list(a)[2:], b[1:], rtol=2e-10, atol=1e-13)

    def test_fine_grid_decimation_replays_all_original_moments(self):
        ref = report.data(ROOT / "confirmation.csv")
        paired = report.data(ROOT / "diagnostics/decimation.csv")
        fine = paired[paired["case"] == "fine"]
        for column in ("batch", "p", "d1", "d2"):
            assert_allclose(fine[column], ref[column], rtol=6e-12, atol=1e-15)
        delta, err = report.decimation(ROOT)
        # Independently jackknife the paired difference.
        ratios = []
        for case in ("fine", "half"):
            rows = paired[paired["case"] == case]
            d, p = rows["d2"], rows["p"]
            ratios.append((d.sum() - d) / (p.sum() - p))
        jack = (ratios[0] - ratios[1]).std() * np.sqrt(len(ref) - 1)
        self.assertAlmostEqual(delta, (ratios[0] - ratios[1]).mean(), delta=1e-8)
        self.assertAlmostEqual(err, jack, delta=1e-9)

    def test_scan_integrity_and_cumulative_ordering(self):
        rows = report.data(ROOT / "diagnostics/scan.csv")
        for name in ("void", "turn"):
            p = rows[rows["case"] == name]["p"].reshape(128, -1)
            self.assertTrue((np.diff(p, axis=1) >= -1e-14).all())
        self.assertTrue(
            np.all(rows[rows["case"] == "turn"]["p"] <= rows[rows["case"] == "void"]["p"])
        )
        curves = list(report.scans(ROOT))
        self.assertEqual([len(x) for _, x, _, _ in curves], [10, 37, 37])
        self.assertEqual(report.zero([1, 2, 3], np.array([3, -1, 2])), 1.75)
        self.assertTrue(np.isnan(report.zero([1, 2], np.array([3, 1]))))
