"""Simultaneous empirical Bernstein bounds on three unnormalized curvatures.

Maurer and Pontil (2009), Theorem 4, https://arxiv.org/abs/0907.3740.
The i.i.d. unit is one residual path. The two void scores share the same
draws, which the union bound permits. See docs/confidence.md.
"""

import argparse
from pathlib import Path

import numpy as np

from . import bounds, confirm, void_bound, void_confirm
from .confirmation_data import read
from .path_moments import HALO_BATCHES, SIZE

CASES = ("halo", "void", "turn")
TAIL_RISK = 0.05 / (2 * len(CASES))


def radius(n, variance, width, *, tail_risk=TAIL_RISK):
    """One-sided theorem applied to a score of known full range width."""
    if n < 2 or variance < 0 or width <= 0 or not np.isfinite([n, variance, width]).all():
        raise ValueError("Invalid count, sample variance or range")
    if not 0 < tail_risk < 1:
        raise ValueError("Tail risk must lie in (0,1)")
    log = np.log(2 / tail_risk)
    return np.sqrt(2 * variance * log / n) + 7 * width * log / (3 * (n - 1))


def corrections(case):
    """Full range width of one draw and signed lower/upper monitoring margins."""
    if case == "halo":
        grid, ix = confirm.mesh()
        variance = 5 * grid[0] / 6
        left = grid[: ix[1] + 1]
        common = (
            bounds.count_deficit(left, bounds.BARRIER)
            + bounds.count_deficit(grid, bounds.BARRIER)
        ) / variance
        early = bounds.early_allowance()
        lower = -common - bounds.count_curvature(left, bounds.BARRIER) - early
        upper = common + bounds.count_curvature(grid, bounds.BARRIER) + early
        factor = 4  # Difference of two signed kernels, each bounded by phi(1)/v.
    else:
        variance = 5 * void_confirm.mesh()[0] / 6
        terms = void_bound.allowance({"void": 1.686, "turn": 1.06}[case])
        lower = terms["monitor_low"] - terms["early"]
        upper = terms["monitor_high"] + terms["early"]
        factor = 2
    return factor / (np.sqrt(2 * np.pi * np.e) * variance), lower, upper


def report(directory):
    directory = Path(directory)
    scores = np.genfromtxt(
        directory / "path-moments.csv", delimiter=",", names=True, dtype=None, encoding="ascii"
    )
    if (
        scores.dtype.names != ("case", "batch", "n", "mean", "mean_square")
        or scores.size != HALO_BATCHES + 2 * void_confirm.BATCHES
    ):
        raise ValueError("Incomplete or duplicate replay")
    results = {}
    for case in CASES:
        s = scores[scores["case"] == case]
        width, lower, upper = corrections(case)
        halo = case == "halo"
        reference = read(
            directory / ("confirmation.csv" if halo else "exits/check.csv"),
            halo=halo,
        )
        target = reference["d2" if halo else case + "_d2"]
        indices = np.arange(HALO_BATCHES if halo else void_confirm.BATCHES)
        if (
            not np.array_equal(indices, s["batch"])
            or not np.array_equal(indices, reference["batch"])
            or not (s["n"] == (SIZE if halo else void_confirm.SIZE)).all()
            or not np.allclose(s["mean"], target, rtol=6e-12, atol=1e-15)
            or not np.isfinite(s["mean_square"]).all()
            or np.any(s["mean_square"] < s["mean"] ** 2)
            or np.any(s["mean_square"] > (width / 2) ** 2)
        ):
            raise ValueError(f"Replay inconsistent with {case} confirmation")
        n = int(s["n"].sum())
        mean = s["mean"].mean()
        variance = (s["mean_square"].mean() - mean**2) * n / (n - 1)
        error = radius(n, variance, width)
        results[case] = {
            "n": n,
            "mean": mean,
            "variance": variance,
            "width": width,
            "radius": error,
            "lower": mean - error + lower,
            "upper": mean + error + upper,
        }
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", default="results")
    args = parser.parse_args()
    for case, row in report(args.directory).items():
        print(case, " ".join(f"{key}={value:.10g}" for key, value in row.items()))
