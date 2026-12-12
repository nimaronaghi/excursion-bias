"""Regression checks on the data shipped with the research repository."""

import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

from excursion_bias.analyze import analyze
from excursion_bias.bounds import report

ROOT = Path(__file__).resolve().parents[1] / "results"


class PublishedResultsTests(unittest.TestCase):
    def test_regenerate_tables_and_covariances_from_batches(self):
        for dataset in ("main", "early"):
            with self.subTest(dataset=dataset), tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp)
                src = ROOT / dataset
                for filename in ("run.json", "batches.csv"):
                    shutil.copy(src / filename, path)
                analyze(path)
                for name in ("summary.csv", "covariance.csv"):

                    def read(base, name=name):
                        return np.loadtxt(base / name, skiprows=1, delimiter=",")

                    assert_allclose(read(src), read(path), atol=2e-11, rtol=2e-9)

    def test_followup_quadratic_sign_including_allowances(self):
        data = report(ROOT / "confirmation.csv")
        self.assertAlmostEqual(data["b2"], -0.082441, places=6)
        self.assertAlmostEqual(data["b2_se"], 0.010056, places=6)
        self.assertLess(data["upper_with_3se"], -0.00117)
