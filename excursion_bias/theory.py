"""Finite-bin first-crossing benchmarks and Lagrangian barrier responses.

For a constant barrier B, the scale-free models depend on nu = B / sqrt(S).
Write F(S) for a cumulative crossing statistic and u = dF / d ln S. Then

    -dF/dB = 2 u / B
    d²F/dB² = 2 (u - nu du/dnu) / B².

Differences of these boundary terms give the derivatives of the entire bin
mass, including the change of weight within a bin. The sharp-k model gives
exact Brownian first passage. For real-space top-hat smoothing of P(k) ~ k^-2,
Rice counts every upcrossing and Hertz treats them as independent events.

See Musso & Sheth (2014), arXiv:1401.8177, eqs. (3), (4), (48), and
Nikakhtar et al. (2018), arXiv:1802.04207, eqs. (8), (9).
"""

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.special import exp1, ndtr, owens_t

_Array = NDArray[np.float64]
_GAMMA = 1.0 / np.sqrt(5.0)  # Capital Gamma. Height-slope correlation squared is 1/6.


def _phi(x: _Array) -> _Array:
    return np.exp(-0.5 * x**2) / np.sqrt(2.0 * np.pi)


def _rice(nu: _Array) -> tuple[_Array, _Array, _Array]:
    """Return mean count A, log-variance rate u and u - nu du/dnu at each edge."""
    # Given height B, 2 sqrt(S) d(delta)/dS is normal with mean nu and variance 5.
    x = _GAMMA * nu
    noise = _phi(nu) * _phi(x) / (2.0 * _GAMMA)
    u = 0.5 * nu * _phi(nu) * ndtr(x) + noise
    # A = integral_nu^infinity 2 u(t) dt/t. The two terms integrate to
    # a Gaussian wedge probability and an exponential integral, respectively.
    count = (
        0.5 * ndtr(-nu)
        + owens_t(nu, _GAMMA)
        + exp1(0.5 * (nu**2 + x**2)) / (4.0 * np.pi * _GAMMA)
    )
    return count, u, nu**2 * u + noise


def predictions(edges: ArrayLike, barrier: float, model: str) -> tuple[_Array, _Array, _Array]:
    """Return (mass, b1, b2) for consecutive positive, increasing variance edges.

    For 'sharp-k' and 'hertz', mass is the first-crossing probability in
    each bin. For 'upcrossing' it is the expected count, which can exceed
    one. No model is renormalized to the supplied range. The responses are
    -mass'/mass and mass''/mass with derivatives taken at fixed edges.
    Bins with zero representable mass have NaN responses.
    """
    s = np.asarray(edges, dtype=np.float64)
    if s.ndim != 1 or s.size < 2 or not np.isfinite(s).all():
        raise ValueError("edges must be a finite 1D array with at least two entries")
    if np.any(s <= 0.0) or np.any(np.diff(s) <= 0.0):
        raise ValueError("variance edges must be positive and strictly increasing")
    if np.ndim(barrier) != 0 or not np.isfinite(barrier) or barrier <= 0.0:
        raise ValueError("barrier must be a finite positive scalar")

    # All Gaussian terms underflow beyond nu = 40. Bound the intermediate
    # powers for bins that begin extremely close to zero variance.
    nu = np.minimum(barrier / np.sqrt(s), 40.0)
    if model == "sharp-k":
        mass = 2.0 * np.diff(ndtr(-nu))
        u = nu * _phi(nu)
        curvature = nu**2 * u
    elif model in ("upcrossing", "hertz"):
        count, u, curvature = _rice(nu)
        mass = np.diff(count)
        if model == "hertz":
            survival = np.exp(-count)
            # Difference of survival probabilities, stable even for rare hits.
            mass = survival[:-1] * (-np.expm1(-mass))
            curvature = survival * (curvature - 2.0 * u**2)
            u = survival * u
    else:
        raise ValueError("model must be 'sharp-k', 'upcrossing', or 'hertz'")

    denominator = np.where(mass > 0.0, mass, np.nan)
    b1 = 2.0 * np.diff(u) / denominator / barrier
    b2 = 2.0 * np.diff(curvature) / denominator / barrier**2
    return mass, b1, b2
