"""One-sided bounds for missed first-hit curvature, specific to the follow-up.

All numbers here concern *unnormalized* second derivatives. The deterministic
bounds apply to population expectations. Monte Carlo uncertainty is separate.
See docs/curvature.md for the proof and scope.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy.special import ndtr, ndtri

from .analyze import ratio
from .certificate import _deficits
from .confirm import mesh
from .theory import _rice

BARRIER = 1.686


def _phi(x):
    return np.exp(-0.5 * x**2) / np.sqrt(2 * np.pi)


def count_deficit(grid, barrier):
    """Mean continuous minus observed upcrossing count after the first node."""
    cumulative = _deficits(np.asarray(grid), barrier, "tophat")
    return cumulative[-1] - cumulative[0]


def count_curvature(grid, barrier):
    """Analytic second B derivative of the expected count deficit.

    Each pair contributes P(X_i < B, X_{i+1} >= B).
    """
    s = np.asarray(grid, dtype=float)
    r = s[:-1] / s[1:]
    scaled = np.sqrt(16 + r * (7 - 2 * r - r**2))
    left = -np.sqrt(r) * (1 + r) / scaled
    right = (4 - r - r**2) / (np.sqrt(r) * scaled)
    h, k = barrier / np.sqrt(s[:-1]), barrier / np.sqrt(s[1:])
    first = _phi(h) * (-h * ndtr(-left * h) - left * _phi(left * h)) / s[:-1]
    second = _phi(k) * (k * ndtr(right * k) - right * _phi(right * k)) / s[1:]
    _, _, boundary = _rice(barrier / np.sqrt(s[[0, -1]]))
    return 2 * (boundary[1] - boundary[0]) / barrier**2 - np.sum(first + second)


def early_allowance():
    """Bound the absolute bin curvature change from extending 1/8 down to 0."""
    a = 1 / 8
    total = 0.0
    for stop in (a, a / 2):
        # Projection variance on the longer interval starting at stop / 2.
        v = 5 * stop / 12
        q = _rice(BARRIER / np.sqrt(stop))[0]
        z = -ndtri(q / 2)
        # Upper bound at the right endpoint plus lower bound magnitude at left.
        total += (2 * z * _phi(z) + q) / v
    # For the remaining dyadic terms use Cauchy-Schwarz at each endpoint.
    stop = a / 4
    x = np.exp(-(BARRIER**2) / (4 * stop))
    return total + 2 * np.sqrt(2) * x / (5 * stop / 12) / (1 - 2 * x)


def allowance():
    """Upper bound on continuous p'' minus grid p'' for (1, 1.5]."""
    grid, ix = mesh()
    variance = 5 * grid[0] / 6
    left = count_deficit(grid[: ix[1] + 1], BARRIER) / variance
    right = count_deficit(grid, BARRIER) / variance + count_curvature(grid, BARRIER)
    return left, right, early_allowance()


def report(path):
    rows = np.genfromtxt(path, names=True, delimiter=",")
    if rows.size != 128 or not np.array_equal(rows["batch"], np.arange(128)):
        raise ValueError("Expected all 128 confirmation batches")
    b2 = ratio(rows["d2"], rows["p"])
    raw = rows["d2"].mean()
    se = rows["d2"].std(ddof=1) / np.sqrt(len(rows))
    left, right, early = allowance()
    return {
        "p": rows["p"].mean(),
        "b2": b2.value,
        "b2_se": b2.se,
        "p_second": raw,
        "p_second_se": se,
        "left": left,
        "right": right,
        "early": early,
        "upper_with_3se": raw + 3 * se + left + right + early,
    }


if __name__ == "__main__":
    for label, value in report(Path("results/confirmation.csv")).items():
        print(f"{label:20} {value: .10g}")
