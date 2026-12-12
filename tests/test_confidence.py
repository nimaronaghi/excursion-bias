"""Finite-sample checks for the three fixed confirmation targets."""

import math
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np

from excursion_bias import bounds, confidence

ROOT = Path(__file__).resolve().parents[1] / "results"


class ConfidenceTests(unittest.TestCase):
    def test_rescaling_and_joint_budget(self):
        log = math.log(240)
        expected = math.sqrt(2 * log / 100) + 7 * log / (3 * 99)
        self.assertAlmostEqual(confidence.radius(100, 4, 2), 2 * expected)
        for args in [(1, 1, 2), (100, -1, 2), (100, 1, 0), (100, np.nan, 1)]:
            with self.assertRaises(ValueError):
                confidence.radius(*args)

    def test_signed_halo_margin_and_all_confirmation_signs(self):
        _, _, upper = confidence.corrections("halo")
        self.assertAlmostEqual(upper, sum(bounds.allowance()), places=13)
        actual = confidence.report(ROOT)
        self.assertLess(actual["halo"]["upper"], 0)
        self.assertGreater(actual["void"]["lower"], 0)
        self.assertLess(actual["turn"]["upper"], 0)
        self.assertEqual(actual["halo"]["n"], 4194304)
        self.assertEqual(actual["void"]["n"], 2097152)
        self.assertEqual(actual["turn"]["n"], 2097152)

    def test_altered_batch_does_not_pass_as_a_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            replica = Path(tmp)
            (replica / "exits").mkdir()
            for name in ["confirmation.csv", "exits/check.csv"]:
                shutil.copyfile(ROOT / name, replica / name)
            lines = (ROOT / "path-moments.csv").read_text().splitlines()
            fields = lines[1].split(",")
            fields[3] = "0.123"
            lines[1] = ",".join(fields)
            (replica / "path-moments.csv").write_text("\n".join(lines) + "\n")
            with self.assertRaises(ValueError):
                confidence.report(replica)
