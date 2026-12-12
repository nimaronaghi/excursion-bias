"""Regression checks on the archived first-exit and separated-repeat runs."""

import csv
import json
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from excursion_bias import void_stats as stats
from excursion_bias.exits import CHANNELS, EDGES
from excursion_bias.void_run import simulate

ROOT = Path(__file__).resolve().parents[1] / "results" / "exits"
# Paths, followed by integer totals through S=20 in channel order.
ARCHIVE = {
    "top": (4_194_304, [2_093_468, 1_439_854, 1_331_749, 654]),
    "early": (1_048_576, [524_164, 360_017, 332_935, 188]),
    "sharp": (2_097_152, [1_482_816, 1_110_127, 775_790, 124_229]),
}


def _table(path):
    """Keep labels and blank cells distinct from the floating-point values."""
    with path.open(encoding="utf8", newline="") as stream:
        header, *rows = csv.reader(stream)
    keys = [row[:4] for row in rows]
    values = np.array([[float(x) if x else np.nan for x in row[4:]] for row in rows])
    return header, keys, values


def _paired_quadratic(data, first, reference):
    """Independent delta-method check using the full four-variable covariance."""
    samples = np.array(
        [
            data[f"{case}_{key}"].sum(axis=1)
            for case in (first, reference)
            for key in ("p", "d2")
        ]
    )
    p, u, q, v = samples.mean(axis=1)
    gradient = np.array([-u / p**2, 1 / p, v / q**2, -1 / q])
    variance = gradient @ np.cov(samples) @ gradient / len(data)
    return u / p - v / q, np.sqrt(variance)


class VoidResultsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.archive = {run: stats.read(ROOT, run) for run in ARCHIVE}

    def test_batch_totals_and_controls(self):
        self.assertEqual(CHANNELS, ("halo", "lower", "void", "repeat"))
        self.assertEqual(EDGES[-1], 20)
        for run, (data, size) in self.archive.items():
            with self.subTest(run=run):
                paths, expected = ARCHIVE[run]
                self.assertEqual(size * len(data), paths)
                counts = np.stack([data[f"{case}_hits"] for case in CHANNELS])
                self.assertTrue(np.all(counts >= 0))
                assert_array_equal(counts, np.rint(counts))
                totals = counts.sum(axis=2)
                self.assertTrue(np.all(totals <= size))
                assert_array_equal(totals.sum(axis=1), expected)
                self.assertTrue(np.all(counts[2] <= counts[1]))
                self.assertTrue(np.all(counts[3].cumsum(1) <= counts[1].cumsum(1)))

                for case, hits in zip(CHANNELS, totals, strict=True):
                    if run == "sharp":
                        p = stats.exact([0, 20], case)[0, 0]
                    elif case != "repeat":
                        p = data[f"{case}_p"].sum(axis=1)
                    else:
                        continue  # No integrated repeat estimator for top-hat paths.
                    # For integrated runs this binomial variance bounds the
                    # conditional variance given the residual trajectories.
                    tolerance = 6 * np.sqrt(size * p * (1 - p)) + 1
                    self.assertTrue(np.all(abs(hits - size * p) <= tolerance), case)
                    if run == "sharp":
                        self.assertLess(
                            abs(hits.sum() - paths * p), 5 * np.sqrt(paths * p * (1 - p))
                        )
                    else:
                        paired = hits / size - p
                        self.assertLess(
                            abs(paired.mean()), 5 * paired.std(ddof=1) / np.sqrt(len(data))
                        )

    def test_wilson_limits_cover_empty_and_complete_bins(self):
        lo, hi = stats.wilson(np.array([0, 1, 50, 99, 100]), 100)
        self.assertEqual(lo[0], 0)
        self.assertEqual(hi[-1], 1)
        self.assertAlmostEqual(hi[0], 1.96**2 / (100 + 1.96**2))
        assert_allclose(lo, 1 - hi[::-1], atol=1e-15)

    def test_brownian_histogram_shapes_including_non_hits(self):
        # Check the timing distribution, including the unobserved tail. Pool
        # early repeat bins through S=4 to keep every expectation above 20.
        data, size = self.archive["sharp"]
        paths = size * len(data)
        reference = {"halo": 12.96693, "lower": 5.48145, "void": 7.50487, "repeat": 2.32058}
        for case, score in reference.items():
            edges = stats.BINS
            if case == "repeat":
                edges = np.r_[0, edges[edges >= 4]]
            counts = stats.total(data[case + "_hits"].sum(0), edges)
            mass = stats.exact(edges, case)[0]
            observed = np.r_[counts, paths - counts.sum()]
            expected = paths * np.r_[mass, 1 - mass.sum()]
            self.assertGreater(expected.min(), 20)
            pearson = np.sum((observed - expected) ** 2 / expected)
            self.assertAlmostEqual(pearson, score, places=5)

    def test_reaggregate_archived_batches(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp)
            for run in ARCHIVE:
                for suffix in (".json", ".csv.gz"):
                    shutil.copyfile(ROOT / (run + suffix), target / (run + suffix))
            stats.summarize(target)
            for filename in ("responses.csv", "histograms.csv"):
                with self.subTest(table=filename):
                    header, keys, expected = _table(ROOT / filename)
                    actual_header, actual_keys, actual = _table(target / filename)
                    self.assertEqual(actual_header, header)
                    self.assertEqual(actual_keys, keys)
                    if filename == "histograms.csv":
                        assert_array_equal(actual[:, :2], expected[:, :2])
                    assert_allclose(actual, expected, rtol=2e-9, atol=2e-11, equal_nan=True)

    def test_paired_horizon_contrasts_at_both_anchors(self):
        for run, anchor in (("top", 0.0625), ("early", 0.03125)):
            with self.subTest(run=run):
                self.assertEqual(
                    json.loads((ROOT / f"{run}.json").read_text())["anchor"], anchor
                )
                data, _ = self.archive[run]
                m = {
                    case: stats.moments(data, case, [0, 20])
                    for case in ("lower", "void", "turn")
                }
                # The quadratic response changes sign when the upper wall
                # moves from collapse to turnaround. Check each sign and the
                # paired differences, allowing three Monte Carlo standard errors.
                for case, sign in (("void", 1), ("turn", -1)):
                    value, influence = stats.estimates(m[case])
                    self.assertGreater(sign * value[2, 0], 3 * stats.se(influence)[2, 0])
                for first, ref in (("void", "lower"), ("turn", "void")):
                    value, error = stats.contrast(m[first], m[ref])
                    self.assertTrue(np.all(value[:, 0] + 3 * error[:, 0] < 0))
                    expected = _paired_quadratic(data, first, ref)
                    assert_allclose(
                        [value[2, 0], error[2, 0]], expected, rtol=2e-10, atol=1e-13
                    )

    def test_analysis_rejects_mismatched_physics_and_batch_sizes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            simulate(root, "top", batches=2, size=32)
            path = root / "top.json"
            meta = json.loads(path.read_text())
            for change in ({"depth": 2.717}, {"size": 0}, {"batches": 3}, {"walls": []}):
                with self.subTest(change=change):
                    path.write_text(json.dumps(meta | change))
                    with self.assertRaises(ValueError):
                        stats.read(root, "top")

    def test_tiny_seeded_replay_and_overwrite_guard(self):
        with tempfile.TemporaryDirectory() as tmp:
            first, second = Path(tmp) / "one", Path(tmp) / "two"
            for run in ARCHIVE:
                with self.subTest(run=run):
                    for directory in (first, second):
                        simulate(directory, run, batches=2, size=32)
                    with self.assertRaises(FileExistsError):
                        simulate(first, run, batches=2, size=32)
                    a, size = stats.read(first, run)
                    b, replay_size = stats.read(second, run)
                    self.assertEqual((size, replay_size), (32, 32))
                    self.assertEqual(a.shape, (2, len(EDGES) - 1))
                    assert_array_equal(a, b)
