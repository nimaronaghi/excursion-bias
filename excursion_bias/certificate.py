"""Monitoring error for scale-free n=-2 walks with a positive constant barrier."""

from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.special import exp1, ndtr, owens_t


def missed_cdf_bound(
    variance: ArrayLike,
    barrier: float,
    *,
    window: Literal["tophat", "gaussian"] = "tophat",
) -> NDArray[np.float64]:
    """Bound continuous minus grid first-hit CDF at each positive variance.

    The walk starts at zero at S=0. Supply strictly increasing nodes, omitting
    zero. Every observed upcrossing uses a distinct continuous upcrossing.
    The expected difference in counts bounds the probability of missing all
    crossings up to the node. The result concerns the model distribution,
    excluding Monte Carlo noise, sampler error and any barrier interpolation.

    Uses Rice's first moment and bivariate normal probabilities. The bound is
    analytical, evaluated in floating point without directed rounding. Very
    small differences can be indistinguishable from zero. A zero output does
    not establish that there were no missed paths.
    """
    s = np.asarray(variance, dtype=np.float64)
    if (
        s.ndim != 1
        or not s.size
        or not np.isfinite(s).all()
        or np.any(s <= 0)
        or np.any(np.diff(s) <= 0)
    ):
        raise ValueError("variance must be a finite, positive, strictly increasing vector")
    if np.ndim(barrier) or not np.isfinite(barrier) or barrier <= 0:
        raise ValueError("barrier must be a finite positive scalar")

    difference = _deficits(s, barrier, window)
    # Count deficits are nonnegative and nondecreasing, up to roundoff.
    return np.clip(np.maximum.accumulate(difference), 0.0, 1.0)


def _deficits(s, barrier, window):
    """Raw count difference from zero, without monotonicity or CDF clipping."""
    r = s[:-1] / s[1:]
    u = np.sqrt(r)
    # For adjacent standardised thresholds h > k, these are the arguments
    # (k/h - rho)/sqrt(1-rho**2) and (h/k - rho)/sqrt(1-rho**2).
    # Cancel (1-r) analytically to avoid losing precision on fine grids.
    if window == "tophat":
        gamma = 1.0 / np.sqrt(5.0)
        d = np.sqrt(16.0 + r * (7.0 - r * (2.0 + r)))
        left = -u * (1.0 + r) / d
        right = (4.0 - r - r * r) / (u * d)
    elif window == "gaussian":
        gamma = 1.0 / np.sqrt(2.0)
        d = np.sqrt(1.0 + r * r)
        left = -u * (1.0 + r) / (d + np.sqrt(2.0))
        right = (1.0 + r) / (u * (d + np.sqrt(2.0) * r))
    else:
        raise ValueError("window must be 'tophat' or 'gaussian'")

    nu = float(barrier) / np.sqrt(s)
    # The continuous count is Q(nu)/2 + T(nu, gamma) + E1(...)/(4*pi*gamma).
    # The same Q(nu)/2 occurs in the grid sum after telescoping. Cancel it.
    continuous = owens_t(nu, gamma) + exp1(0.5 * (1.0 + gamma**2) * nu**2) / (
        4.0 * np.pi * gamma
    )
    sampled = np.empty_like(nu)
    sampled[0] = 0.5 * ndtr(-nu[0])
    sampled[1:] = owens_t(nu[:-1], left) + owens_t(nu[1:], right)
    return continuous - np.cumsum(sampled)
