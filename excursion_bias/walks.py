"""Exact Gaussian transitions for a real-space top hat and P(k) proportional to k^-2.

The two state variables X and J give delta = A + X - J. A is the shared
intercept integrated out in the analysis. All times are variances.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray

Vector = NDArray[np.float64]


def positive_grid(values: ArrayLike) -> Vector:
    grid = np.asarray(values, dtype=float)
    if (
        grid.ndim != 1
        or len(grid) < 2
        or not np.isfinite(grid).all()
        or grid[0] <= 0
        or np.any(np.diff(grid) <= 0)
    ):
        raise ValueError("Expected at least two increasing, positive, finite variances")
    return grid


def covariance(grid: ArrayLike) -> Vector:
    """Dense covariance for small, independent Cholesky checks only."""
    s = positive_grid(grid)
    small = np.minimum.outer(s, s)
    return small * (5 - (small / np.maximum.outer(s, s)) ** 2) / 4


def monitoring_grid(edges: ArrayLike, max_step: float, stride: int = 4):
    """Include every output edge in both the fine mesh and its decimation."""
    edges = positive_grid(edges)
    if not np.isfinite(max_step) or max_step <= 0 or not isinstance(stride, int) or stride < 1:
        raise ValueError("Require a positive log step and a positive integer stride")
    counts = stride * np.ceil(np.diff(np.log(edges)) / (stride * max_step)).astype(int)
    grid = np.concatenate(
        [
            [edges[0]],
            *(
                np.geomspace(lo, hi, n + 1)[1:]
                for lo, hi, n in zip(edges[:-1], edges[1:], counts)
            ),
        ]
    )
    return grid, np.r_[0, np.cumsum(counts)]


def coefficients(grid: ArrayLike) -> Vector:
    """Columns give r², sd(dX), regression of dJ on dX and residual sd."""
    s = positive_grid(grid)
    r = s[:-1] / s[1:]
    scale = np.sqrt(15 * np.diff(s) / 8)
    # Factored variance avoids subtracting nearly identical numbers for r ~ 1.
    spread = (1 - r) * np.sqrt((4 * r**2 + 7 * r + 4) / 45)
    return np.column_stack((r**2, scale, (1 + r + r**2) / 3, scale * spread))


def residual_walk(grid: ArrayLike, size: int, rng: np.random.Generator):
    """Yield (residual height, J) at each node, with no path matrix."""
    s = positive_grid(grid)
    j = rng.normal(0, np.sqrt(3 * s[0] / 8), size)
    x = (5 / 3) * j
    yield x - j, j
    for r2, sd, mean, noise in coefficients(s):
        dx, dz = rng.standard_normal((2, size))
        dx *= sd
        x += dx
        j = r2 * j + mean * dx + noise * dz
        yield x - j, j


def record_maxima(grid, indices, size, rng, strides=(1, 2, 4)):
    """Running maxima at bin edges for nested observations of the same walk."""
    indices = np.asarray(indices)
    if (
        indices.ndim != 1
        or len(indices) < 2
        or indices.dtype.kind not in "iu"
        or indices[0] != 0
        or indices[-1] != len(grid) - 1
        or np.any(indices[1:] <= indices[:-1])
    ):
        raise ValueError("Bin indices must increase from zero to the last node")
    if not strides or any(k < 1 or np.any(indices % k) for k in strides):
        raise ValueError("Each stride must include all output edges")
    values = residual_walk(grid, size, rng)
    start, initial_j = next(values)
    current = np.tile(start, (len(strides), 1))
    maxima = np.empty((len(strides), len(indices), size))
    maxima[:, 0] = current
    edge = 1
    for i, (height, _) in enumerate(values, 1):
        for k, stride in enumerate(strides):
            if i % stride == 0:
                np.maximum(current[k], height, out=current[k])
        if i == indices[edge]:
            maxima[:, edge] = current
            edge += 1
    return maxima, initial_j
