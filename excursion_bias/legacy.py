"""Audit a six-bin environmental slope estimator in the linear-response limit."""

import numpy as np
from scipy.special import ndtr


def calibration():
    """Return slope gains under R(z)=1+alpha*z for three bin conventions.

    R is a local linear perturbation of the abundance ratio at alpha=0.
    There is no assumption that a global linear probability law is physical.
    """
    edges = np.arange(4.0)
    centers = edges[:-1] + 0.5
    probability = np.diff(ndtr(edges))
    moment = -np.diff(np.exp(-0.5 * edges**2) / np.sqrt(2 * np.pi))
    conditional_mean = moment / probability
    rounded = np.array([0.34, 0.136, 0.021])
    return {
        "midpoint_exact_weights": float(np.mean(conditional_mean / centers)),
        "midpoint_archived_weights": float(np.mean(moment / (rounded * centers))),
        "conditional_mean_exact_weights": float(
            np.mean(moment / (probability * conditional_mean))
        ),
    }


if __name__ == "__main__":
    for name, gain in calibration().items():
        print(f"{name:34} {gain:.9f}")
