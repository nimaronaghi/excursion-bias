"""Joint intervals for normalized quadratic bias.

The original data use a post hoc sensitivity analysis. The fresh replication
fixed the same 12-tail procedure before sampling. See docs/ratio-bounds.md
and docs/replication.md for the distinct scopes of coverage.
"""

import argparse
from pathlib import Path

import numpy as np

from . import bounds, confidence, confirm, void_confirm
from .confirmation_data import read
from .exits import DEPTH, HEIGHT
from .theory import _rice

# Two tails for each of p and p'' in three fixed targets.
TAIL_RISK = 0.05 / (4 * len(confidence.CASES))


def _probabilities(root):
    halo = read(root / "confirmation.csv", halo=True)
    void = read(root / "exits/check.csv", halo=False)
    return {
        "halo": halo["p"].mean(),
        "void": void["void_p"].mean(),
        "turn": void["turn_p"].mean(),
    }


def probability_corrections(case):
    """Lower and upper bounds on continuous minus monitored crossing probability."""
    if case == "halo":
        grid, ix = confirm.mesh()
        wall = bounds.BARRIER
        loss = bounds.count_deficit(grid[: ix[1] + 1], wall)
        gain = bounds.count_deficit(grid, wall)
        early = _rice(wall / np.sqrt(grid[0]))[0]
    else:
        grid = void_confirm.mesh()
        upper = {"void": HEIGHT, "turn": 1.06}[case]
        # A hidden upper crossing can remove a void, a hidden lower one can add it.
        loss = bounds.count_deficit(grid, upper)
        gain = bounds.count_deficit(grid, DEPTH)
        early = _rice(np.array([upper, DEPTH]) / np.sqrt(grid[0]))[0].sum()
    return -loss - early, gain + early


def ratio_interval(curvature, probability):
    """Divide closed intervals, returning a vacuous bound if zero remains possible."""
    lo, hi = probability
    if (
        not np.isfinite([*curvature, lo, hi]).all()
        or curvature[0] > curvature[1]
        or not 0 <= lo <= hi <= 1
    ):
        raise ValueError("Invalid curvature or probability interval")
    if lo == 0:
        return -np.inf, np.inf
    endpoints = np.divide.outer(curvature, probability)
    return endpoints.min(), endpoints.max()


def report(directory):
    """Compute three simultaneous ratio bounds from the published confirmation layout."""
    root = Path(directory)
    probabilities = _probabilities(root)
    # Reuse the checked score moments, never the six-tail confidence endpoints.
    scores = confidence.report(root)
    results = {}
    for case, row in scores.items():
        n = row["n"]
        p, curvature = probabilities[case], row["mean"]
        # Maurer & Pontil (2009), Theorems 1 and 4, one tail per application.
        p_radius = np.sqrt(np.log(1 / TAIL_RISK) / (2 * n))
        radius = confidence.radius(n, row["variance"], row["width"], tail_risk=TAIL_RISK)
        p_low, p_high = probability_corrections(case)
        _, d_low, d_high = confidence.corrections(case)
        mass = (max(0.0, p - p_radius + p_low), min(1.0, p + p_radius + p_high))
        second = (curvature - radius + d_low, curvature + radius + d_high)
        lower, upper = ratio_interval(second, mass)
        results[case] = {
            "n": n,
            "p": p,
            "p_radius": p_radius,
            "p_lower": mass[0],
            "p_upper": mass[1],
            "curvature": curvature,
            "curvature_radius": radius,
            "curvature_lower": second[0],
            "curvature_upper": second[1],
            "b2_lower": lower,
            "b2_upper": upper,
        }
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", default="results")
    args = parser.parse_args()
    print("Quadratic bias | 95% joint ratio bounds | separate 12-tail family")
    for case, row in report(args.directory).items():
        print(case, " ".join(f"{key}={value:.10g}" for key, value in row.items()))
