"""End-to-end confirmation paths and tail-sensitive numerical checks."""

import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.special import ndtr

from excursion_bias import confirm, display_walks, exits, void_confirm, void_run, void_stats
from excursion_bias.estimators import integrated
from excursion_bias.walks import residual_walk


class FollowupTests(unittest.TestCase):
    def test_halo_confirmation_executes_and_replays(self):
        with tempfile.TemporaryDirectory() as tmp:
            a, b = Path(tmp) / "one.csv", Path(tmp) / "two.csv"
            for dest in (a, b):
                confirm.run(dest, batches=3, size=1024)
            self.assertEqual(a.read_bytes(), b.read_bytes())
            table = np.genfromtxt(a, names=True, delimiter=",")
            assert_array_equal(table["batch"], np.arange(3))
            self.assertTrue(np.all((table["p"] > 0) & (table["p"] < 1)))
            with self.assertRaises(FileExistsError):
                confirm.run(a, batches=3, size=1024)

    def test_two_wall_confirmation_executes_and_replays(self):
        # Keep the production mesh and seed order. Only the number of draws changes.
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(void_confirm, "SIZE", 64),
            patch.object(void_confirm, "BATCHES", 2),
        ):
            dest = Path(tmp) / "check.csv"
            with patch.object(sys, "argv", ["void_confirm", str(dest)]):
                void_confirm.main()
                with self.assertRaises(FileExistsError):
                    void_confirm.main()
            arr = np.loadtxt(dest, delimiter=",", skiprows=1)
            for i, seq in enumerate(np.random.SeedSequence(void_confirm.SEED).spawn(2)):
                assert_allclose(arr[i, 1:], void_confirm.batch(np.random.default_rng(seq)))
            self.assertTrue(np.all(arr[:, 1] >= arr[:, 4]))

    def test_direct_halo_and_competing_sampler_use_the_same_law(self):
        size = 192
        anchor = 0.0625
        keys = np.array([0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2])
        with patch.object(exits, "EDGES", keys):
            m, _ = exits.correlated_batch(
                size, np.random.default_rng(31), anchor=anchor, step=0.05
            )
        rng = np.random.default_rng(31)
        variance = 5 * anchor / 6
        rng.normal(0, np.sqrt(variance), size)
        grid, ix = exits.monitoring_grid(np.r_[anchor, keys[1:]], 0.05)
        values = np.stack([x for x, _ in residual_walk(grid, size, rng)])
        maxima = np.maximum.accumulate(values, axis=0)[ix]
        maxima[0] = -np.inf
        reference = integrated(maxima, exits.HEIGHT, variance)
        assert_allclose(m[0], np.array(reference).mean(-1), atol=2e-15)

    def test_tail_mass_is_not_a_difference_of_rounded_ones(self):
        self.assertEqual(ndtr(10) - ndtr(9), 0)
        p, _, _ = exits.increment(np.array([9.0]), np.array([10.0]), 1)
        self.assertGreater(p, 0)
        assert_allclose(p, ndtr(-9) - ndtr(-10), rtol=1e-13)
        for bound, value in ((np.inf, 1.0), (-np.inf, 0.0)):
            assert_allclose(exits.lower_moments(np.array([bound]), 1.0), [value, 0, 0])

    def test_shifted_repeat_moves_only_the_first_leg(self):
        edges = np.array([0.0, 5.0, 10.0, 20.0])
        mass, d1, d2 = void_stats.exact(edges, "repeat")

        def reflection(shift):
            return np.diff(np.r_[0, 2 * ndtr(-(3 * exits.DEPTH + shift) / np.sqrt(edges[1:]))])

        h = 0.0005
        assert_allclose(mass, reflection(0))
        assert_allclose(d1, (reflection(h) - reflection(-h)) / (2 * h), rtol=3e-7)
        assert_allclose(
            d2, (reflection(h) + reflection(-h) - 2 * reflection(0)) / h**2, rtol=3e-6
        )

    def test_display_markers_and_missing_hits(self):
        g = np.arange(5)
        y = np.array([0.0, -2.0, 0.0, 2.0, -2.0])
        self.assertEqual(display_walks.crossing(g, y, -1.0), (1, 0.5))
        self.assertEqual(display_walks.crossing(g, y, -1.0, 2), (4, 3.75))
        with self.assertRaises(ValueError):
            display_walks.crossing(g, y, 3.0)

    def test_preexisting_metadata_prevents_partial_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "sharp.json").write_text("{}")
            with self.assertRaises(FileExistsError):
                void_run.simulate(tmp, "sharp", 2, 32)
            self.assertFalse((root / "sharp.csv.gz").exists())
