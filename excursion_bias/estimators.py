"""Unnormalized bin probabilities and response numerators, per independent batch."""

from __future__ import annotations

import numpy as np
from scipy.special import ndtr


def integrated(maxima, barrier, variance):
    """Integrate the Gaussian intercept in every first-hit bin.

    maxima has shape (edges, paths). Return three arrays (bins, paths).
    The final two outputs are derivatives with respect to an added background.
    """
    if not np.isfinite(variance) or variance <= 0 or not np.isfinite(barrier):
        raise ValueError("Expected positive intercept variance and finite barrier")
    z = (barrier - maxima) / np.sqrt(variance)
    pdf = np.exp(-0.5 * z**2) / np.sqrt(2 * np.pi)
    # Use survival differences in the upper tail, CDF differences in the lower.
    mass = np.where(z[1:] > 0, np.diff(ndtr(-z), axis=0), -np.diff(ndtr(z), axis=0))
    # A -infinity initial maximum is a useful sentinel for a bin starting
    # before monitoring. The limit of z phi(z) is zero at either infinity.
    weighted = np.multiply(z, pdf, out=np.zeros_like(pdf), where=pdf != 0)
    return mass, np.diff(pdf, axis=0) / np.sqrt(variance), np.diff(weighted, axis=0) / variance


def projection(anchor: float, environment: float):
    """Covariances of delta(environment)/environment with A and J(anchor)."""
    if not 0 < environment <= anchor:
        raise ValueError("The environmental scale must precede or equal the anchor")
    q = (environment / anchor) ** 2
    return 5 / 4 - 5 * q / 12, q / 4


def summarize(maxima, initial_j, intercept, anchor, barrier, environment):
    """Compute correlated estimates before taking ratios across batches."""
    var_a, var_j = 5 * anchor / 6, 3 * anchor / 8
    p, d, d2 = integrated(maxima, barrier, var_a)
    j = initial_j / var_j
    c, e = projection(anchor, environment)
    raw = np.diff((maxima + intercept >= barrier).astype(np.int8), axis=0)
    score = intercept / var_a
    terms = {
        "p": p,
        "d1": d,
        "d2": d2,
        "sample_p": raw,
        "sample_d1": raw * score,
        "sample_d2": raw * (score**2 - 1 / var_a),
        "env_d1": c * d + e * j * p,
        "env_d2": c**2 * d2 + 2 * c * e * j * d + e**2 * (j**2 - 1 / var_j) * p,
    }
    return {key: val.mean(axis=1) for key, val in terms.items()}
