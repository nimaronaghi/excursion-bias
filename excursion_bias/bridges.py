"""Brownian first hits with exact one-sided bridge probabilities.

Given endpoints x,y below h, reflection gives the conditional probability
exp(-2(h-x)(h-y)/ds) of reaching h during the step. It is one if either
endpoint reaches h. Reflect the signs for the lower barrier. One uniform
draw per path and step puts the two events at opposite ends of [0,1).
This preserves both one-sided first-hit distributions exactly. To count
separated repeats we advance at most one stage per step, alternating hits
of -depth, zero, and -depth. While waiting for zero we use the upper-hit
uniform again, since visiting +height implies visiting the nonnegative side.

The following total variation bound is per trajectory, in exact arithmetic.
For the four channels, call a step bad if its minimum is at most -depth
and its maximum is at least zero. This includes every step with multiple
successive stages and every step visiting both outer barriers. For the
first three channels alone only visits to both outer barriers are bad.

Condition on the endpoints and on matching states up to the current step.
Write e for the true probability of a bad step and b <= e for visiting
both outer barriers. When watching the lower and upper barriers, the
simulated overlap c = max(p_upper + p_lower - 1, 0) satisfies c <= b.
Compared with exact single-step flags, this increases each single-hit
probability by b-c and decreases the no-hit probability by b-c. Thus all
good outcomes can be matched except possibly b-c of the no-hit mass.
This also covers a return already completed with the upper wall still unseen:
both the final lower hit and the first upper hit are tracked, and the joint
flag law has total variation 2(b-c), still at most 2e.
When watching zero and +height, nesting gives the exact pair of flags.
Either way, the conditional mismatch probability is at most e+b-c <= 2e.

Average over the endpoint. Starting at the first side reached (time zero
if already outside), the walk must travel at least W = depth to the other
side of the bad-step interval, or W = depth + height for three channels.
Strong Markov and reflection bound this probability by 2 Q(W/sqrt(ds)),
where Q is the normal upper tail. Coupling the bridges in order and taking
a union bound gives TV <= 4 n Q(W/sqrt(ds)) for n steps. Missing multiple
repeat stages alone has probability at most 2 n Q(depth/sqrt(ds)).
The bound excludes finite-precision effects. A float64 uniform is spaced
at 2**-53, so rare probabilities can round to zero in 1 - p_lower.
"""

from __future__ import annotations

from math import ceil, sqrt

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.special import ndtr


def _mesh(edges: ArrayLike, depth: float, height: float) -> tuple[int, int, float]:
    s = np.asarray(edges, dtype=float)
    if s.ndim != 1 or len(s) < 2 or s[0] != 0 or not np.isfinite(s).all():
        raise ValueError("Expected a finite 1D grid starting at zero")
    bins = len(s) - 1
    width = float(s[-1]) / bins
    if width <= 0 or not np.allclose(np.diff(s), width, rtol=1e-12, atol=0):
        raise ValueError("Expected strictly increasing, uniformly spaced edges")
    for level in (depth, height):
        if np.ndim(level) or not np.isfinite(level) or level <= 0:
            raise ValueError("Depth and height must be positive finite scalars")
    substeps = max(1, ceil(width * 16))
    return bins, substeps, width / substeps


def bridge_tv_bound(
    edges: ArrayLike, depth: float, height: float, *, repeat: bool = True
) -> float:
    """Bound per-path joint error, excluding rounding and random number error.

    Use repeat=False for the sharper bound on just the first three rows.
    For an entire independent sample multiply by the path count and cap at 1.
    A numerical zero can indicate Gaussian-tail underflow.
    """
    bins, substeps, ds = _mesh(edges, depth, height)
    width = depth if repeat else depth + height
    return min(1.0, 4 * bins * substeps * float(ndtr(-width / sqrt(ds))))


def bridge_counts(
    edges: ArrayLike,
    depth: float,
    height: float,
    size: int,
    rng: np.random.Generator,
) -> NDArray[np.int64]:
    """Return four rows of hit counts on a uniform variance grid from zero.

    Rows count first hits of +height, first hits of -depth, hits of -depth
    before +height, and completion of the ordered sequence -depth, 0, -depth.
    Upper priority on overlaps applies only to row three. Row four ignores
    the upper barrier. Each path contributes at most once to each row.
    Divide by size for unconditional bin masses, retaining censored paths
    in the denominator. Bins wider than 1/16 are subdivided equally.
    """
    bins, substeps, ds = _mesh(edges, depth, height)
    if not isinstance(size, (int, np.integer)) or isinstance(size, bool) or size < 1:
        raise ValueError("size must be a positive integer")
    counts = np.zeros((4, bins), dtype=np.int64)
    x = np.zeros(size)
    seen_upper = np.zeros(size, dtype=bool)
    seen_lower = np.zeros(size, dtype=bool)
    returned = np.zeros(size, dtype=bool)
    repeated = np.zeros(size, dtype=bool)
    scale = sqrt(ds)
    factor = -2.0 / ds
    for i in range(bins):
        for _ in range(substeps):
            y = x + rng.normal(0.0, scale, size)
            u = rng.random(size)
            p_upper = np.exp(factor * np.maximum(height - x, 0) * np.maximum(height - y, 0))
            p_lower = np.exp(factor * np.maximum(depth + x, 0) * np.maximum(depth + y, 0))
            p_zero = np.exp(factor * np.maximum(-x, 0) * np.maximum(-y, 0))
            upper = u < p_upper
            lower = u >= 1.0 - p_lower
            first_lower = lower & ~seen_lower
            counts[0, i] += np.count_nonzero(upper & ~seen_upper)
            counts[1, i] += np.count_nonzero(first_lower)
            seen_upper |= upper
            counts[2, i] += np.count_nonzero(first_lower & ~seen_upper)
            # Update in reverse order so a step advances at most one stage.
            first_repeat = returned & lower & ~repeated
            counts[3, i] += np.count_nonzero(first_repeat)
            repeated |= first_repeat
            returned |= seen_lower & (u < p_zero)
            seen_lower |= lower
            x = y
    return counts
