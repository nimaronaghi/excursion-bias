"""Independent illustrative paths. The selected examples never enter the estimates."""

import numpy as np

from .walks import residual_walk


def paths(correlated, seed, size=256, steps=1000):
    """Sample on the linear display grid including the deterministic origin."""
    grid = np.linspace(0, 20, steps + 1)
    rng = np.random.default_rng(seed)
    curves = np.zeros((steps + 1, size))
    if correlated:
        intercept = rng.normal(0, np.sqrt(5 * grid[1] / 6), size)
        for i, (x, _) in enumerate(residual_walk(grid[1:], size, rng), 1):
            curves[i] = x + intercept
    else:
        curves[1:] = rng.normal(0, np.sqrt(grid[1]), (steps, size)).cumsum(0)
    return grid, curves


def crossing(grid, y, barrier, start=0):
    """First interpolated contact of the plotted polyline after a vertex."""
    hit = y >= barrier if y[start] < barrier else y <= barrier
    where = np.flatnonzero(hit[start + 1 :])
    if len(where) == 0:
        raise ValueError("No displayed crossing")
    j = start + 1 + where[0]
    fraction = (barrier - y[j - 1]) / (y[j] - y[j - 1])
    return j, grid[j - 1] + fraction * (grid[j] - grid[j - 1])
