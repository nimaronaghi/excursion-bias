"""Brownian first exit through a specified wall of an absorbing interval.

See Sheth & van de Weygaert (2004), arXiv:astro-ph/0311260, and D'Amico
et al. (2011), arXiv:1011.1229, for the two equivalent first-passage series.
We integrate each term over the bin and differentiate at fixed interval width.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.special import erf, erfc

_Vector = NDArray[np.float64]
_SCALE = np.sqrt(2.0 / np.pi)
_ROOT2 = np.sqrt(2.0)


def _image_bin(lo: _Vector, hi: _Vector, distance: float, width: float) -> _Vector:
    """Image increments over (lo, hi], where hi <= width**2 / 4.

    At distance z = distance + 2 k width, the CDF contribution is
    sign(z) erfc(|z| / sqrt(2 S)). Its first derivative is negative
    for *both* signs of z. Its second is twice the signed exit flux.
    """
    result = np.zeros((3, lo.size))
    if not lo.size:
        return result
    root_hi = np.sqrt(hi)
    root_lo = np.sqrt(lo)
    for k in range(-3, 4):
        z = distance + 2 * k * width
        sign = np.sign(z)
        a = abs(z) / root_hi
        b = np.divide(abs(z), root_lo, out=np.full_like(lo, np.inf), where=lo > 0)

        # Use the smaller tail. For close endpoints integrate the normal
        # density by its symmetric Taylor expansion to avoid cancellation.
        prob = np.where(
            b < 1.0,
            erf(b / _ROOT2) - erf(a / _ROOT2),
            erfc(a / _ROOT2) - erfc(b / _ROOT2),
        )
        close = (b < 40.0) & ((b - a) * (1.0 + b) < 0.01)
        if np.any(close):
            mid = (a[close] + b[close]) / 2
            dz = (
                a[close]
                * (hi[close] - lo[close])
                / (root_lo[close] * (root_hi[close] + root_lo[close]))
            )
            m2 = mid**2
            correction = (m2 - 1) / 24 + dz**2 * (m2**2 - 6 * m2 + 3) / 1920
            prob[close] = _SCALE * np.exp(-m2 / 2) * dz * (1 + dz**2 * correction)
        result[0] += sign * prob

        # Differentiate the CDF at the endpoints. Use expm1 for nearby
        # times, where each kernel difference can be tiny compared to its terms.
        safe_a, safe_b = np.minimum(a, 40.0), np.minimum(b, 40.0)
        end = _SCALE * np.exp(-0.5 * safe_a**2) / root_hi
        start = np.divide(
            _SCALE * np.exp(-0.5 * safe_b**2),
            root_lo,
            out=np.zeros_like(lo),
            where=lo > 0,
        )
        for order, factor in ((1, -1.0), (2, z)):
            if order == 2:
                end = end / hi
                start = np.divide(start, lo, out=np.zeros_like(lo), where=lo > 0)
            diff = end - start
            adjacent = (lo > 0.5 * hi) & (a < 40.0)
            ratio = (hi[adjacent] - lo[adjacent]) / lo[adjacent]
            log_ratio = (order - 0.5) * np.log1p(ratio) - 0.5 * a[adjacent] ** 2 * ratio
            diff[adjacent] = -end[adjacent] * np.expm1(log_ratio)
            result[order] += factor * diff
    return result


def _spectral_bin(lo: _Vector, hi: _Vector, distance: float, other: float) -> _Vector:
    """Integrate the sine expansion for lo >= (distance + other)**2 / 8."""
    width = distance + other
    j = np.arange(1, 13)
    omega = j * np.pi / width
    # Evaluate the phase from the closer wall. At the midpoint remove
    # exact zeros so roundoff in cos(pi/2) cannot dominate a late tail.
    if distance == other:
        sine = np.array([0, 1, 0, -1])[j % 4]
        cosine = np.array([1, 0, -1, 0])[j % 4]
    else:
        phase = omega * min(distance, other)
        sine, cosine = np.sin(phase), np.cos(phase)
        if distance > other:
            sine *= (-1) ** (j + 1)
            cosine *= (-1) ** j
    # For a narrow bin, exp(-rate*lo) - exp(-rate*hi) would lose digits.
    rate = 0.5 * omega[:, None] ** 2
    weights = np.exp(-rate * lo) * (-np.expm1(-rate * (hi - lo)))
    coefficients = np.array([sine / omega, cosine, -sine * omega])
    return (2.0 / width) * (coefficients @ weights)


def brownian_exit(
    edges: ArrayLike, lower_depth: float, upper_height: float, side: str = "lower"
) -> tuple[_Vector, _Vector, _Vector]:
    """Return (mass, d1, d2) for Brownian first exits in adjacent variance bins.

    The process starts at zero with Var[W(S)] = S. Stop at its first exit
    from (-lower_depth, upper_height), accepting only exits through "side".
    Each bin is (edges[i], edges[i+1]]. Edges are nonnegative and strictly
    increasing, with an optional final +infinity. No-hit and opposite-side
    paths are retained in the denominator.

    d1 and d2 are *unnormalized* derivatives of the bin probability for
    W(S) + Delta at Delta = 0. The lower distance becomes a + Delta, the
    upper b - Delta, so L = a + b stays fixed. There is no factorial in d2.
    These are continuum probabilities, independent of any monitoring mesh.

    The image cutoff |k| <= 3 at S/L² <= 1/4 places the omitted images
    at least 7 L away, giving exp(-98) or smaller. For S/L² >= 1/8 the
    first omitted sine mode is j=13 with exp(-169 pi² / 16). Including
    derivatives, the resulting absolute truncation errors in (p,Ld1,L²d2)
    are below 1e-39 by geometric tail bounds. Floating-point errors are
    separate, especially for near-zero derivatives and extreme scale ratios.
    """
    t = np.asarray(edges, dtype=np.float64)
    if (
        t.ndim != 1
        or len(t) < 2
        or not np.isfinite(t[:-1]).all()
        or t[0] < 0
        or not np.all(t[1:] > t[:-1])
    ):
        raise ValueError("edges must be a strictly increasing nonnegative vector")
    if side not in ("lower", "upper"):
        raise ValueError("side must be 'lower' or 'upper'")
    for wall in (lower_depth, upper_height):
        if np.ndim(wall) or not np.isfinite(wall) or wall <= 0:
            raise ValueError("both wall distances must be finite positive scalars")
    a, b = float(lower_depth), float(upper_height)
    distance, other = (a, b) if side == "lower" else (b, a)
    width = a + b
    cut = width * width / 8
    if not (0 < cut < np.inf):
        raise ValueError("interval width squared must be representable")
    lo, hi = t[:-1], t[1:]
    early = hi <= 2 * cut
    late = (~early) & (lo >= cut)
    wide = ~(early | late)
    result = np.empty((3, len(lo)))
    result[:, early] = _image_bin(lo[early], hi[early], distance, width)
    result[:, late] = _spectral_bin(lo[late], hi[late], distance, other)

    # For wide bins, use the exact eventual splitting probability and remove
    # only the two excluded tails. In particular the second derivative for
    # (0, infinity) is exactly zero, even for very asymmetric intervals.
    if np.any(wide):
        start, stop = lo[wide], hi[wide]
        # Bins are disjoint. At most one contains the entire [cut, 2*cut].
        if start.size != 1:
            raise ArithmeticError("Overlapping wide intervals")
        total = np.array([other / width, -1.0 / width, 0.0])
        result[:, wide] = total[:, None]
        if start[0] > 0:
            result[:, wide] -= _image_bin(np.zeros_like(start), start, distance, width)
        if np.isfinite(stop[0]):
            result[:, wide] -= _spectral_bin(stop, np.full_like(stop, np.inf), distance, other)
    if side == "upper":
        result[1] *= -1
    return result[0], result[1], result[2]
