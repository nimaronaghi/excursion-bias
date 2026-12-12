"""Curvature allowances for competing exits on the fixed confirmation mesh.

All bounds refer to the unnormalized second shift derivative of the cumulative
lower-first probability. See docs/void-bound.md for the pathwise argument.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from scipy.special import ndtri

from .analyze import ratio
from .bounds import count_curvature, count_deficit
from .exits import DEPTH, HEIGHT
from .theory import _phi, _rice
from .void_confirm import BATCHES, mesh

_CASES = (("void", HEIGHT), ("turn", 1.06))
_COLUMNS = ("batch", *(f"{case}_{key}" for case, _ in _CASES for key in ("p", "d1", "d2")))


def early_allowance(anchor: float, depth: float, height: float) -> float:
    """Absolute curvature allowance for extending continuous monitoring to zero."""
    distances = np.asarray([depth, height], dtype=float)
    if (
        not (0 < anchor < np.inf)
        or not np.isfinite(distances).all()
        or min(distances) < 2 * np.sqrt(anchor)
    ):
        raise ValueError("The early-time bound requires both initial peak heights >= 2")
    # Restoring [stop/2, stop) may either add or remove a lower-first event.
    # The discrepancy requires at least one hit before stop, on either wall.
    total = 0.0
    stop = anchor
    for _ in range(3):
        q = np.sum(_rice(distances / np.sqrt(stop))[0])
        if q == 0:
            break  # Use the exponential envelope instead of a normal quantile.
        z = -ndtri(q / 2)
        variance = 5 * stop / 12
        total += (2 * z * _phi(z) + q) / variance
        stop *= 0.5
    # E[score²] = 2 / variance² and q <= 2 exp(-min(distance)² / (2 stop)).
    # Successive terms in the resulting bound shrink by a factor at most 2x.
    x = np.exp(-(np.min(distances) ** 2) / (4 * stop))
    return float(total + 2 * x / (5 * stop / 12) / (1 - 2 * x))


def allowance(height: float) -> dict[str, float]:
    """Signed post-anchor endpoints and absolute early allowance, in p'' units."""
    grid = mesh()
    variance = 5 * grid[0] / 6
    lower = count_deficit(grid, DEPTH)
    upper = count_deficit(grid, height)
    common = (lower + upper) / variance
    # A missed lower exit can add to the indicator, a missed upper can remove it.
    # Their roles reverse for the negative part of the Gaussian second score.
    return {
        "lower_deficit": float(lower),
        "upper_deficit": float(upper),
        "monitor_low": float(-count_curvature(grid, height) - common),
        "monitor_high": float(count_curvature(grid, DEPTH) + common),
        "early": early_allowance(grid[0], DEPTH, height),
    }


def report(path) -> dict[str, dict[str, float]]:
    """Summarize the independent confirmation batches with a three-SE check."""
    rows = np.genfromtxt(path, names=True, delimiter=",", ndmin=1)
    if (
        rows.dtype.names != _COLUMNS
        or rows.size != BATCHES
        or not np.array_equal(rows["batch"], np.arange(BATCHES))
        or any(not np.isfinite(rows[key]).all() for key in _COLUMNS)
    ):
        raise ValueError(f"Expected {BATCHES} complete, ordered, finite confirmation batches")
    result = {}
    for case, height in _CASES:
        mass, curvature = rows[f"{case}_p"], rows[f"{case}_d2"]
        if np.any((mass < 0) | (mass > 1)) or not mass.mean() > 0:
            raise ValueError("Invalid lower-exit probabilities")
        b2 = ratio(curvature, mass)
        mean = float(curvature.mean())
        se = float(curvature.std(ddof=1) / np.sqrt(BATCHES))
        terms = allowance(height)
        result[case] = {
            "height": height,
            "p": float(mass.mean()),
            "b2": float(b2.value),
            "b2_se": float(b2.se),
            "p_second": mean,
            "p_second_se": se,
            **terms,
            "lower_with_3se": mean - 3 * se + terms["monitor_low"] - terms["early"],
            "upper_with_3se": mean + 3 * se + terms["monitor_high"] + terms["early"],
        }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", nargs="?", type=Path, default=Path("results/exits/check.csv"))
    for label, values in report(parser.parse_args().path).items():
        print(label)
        for key, value in values.items():
            print(f"  {key:20} {value: .10g}")
