"""Shared input checks for the fixed halo and two-barrier confirmation experiments."""

import numpy as np

from . import confirm, void_confirm

HALO_FIELDS = ("batch", "p", "d1", "d2")
VOID_FIELDS = ("batch", *(f"{c}_{k}" for c in ("void", "turn") for k in ("p", "d1", "d2")))


def read(path, *, halo):
    """Reject malformed batches before calculating ratios or combining score moments."""
    fields = HALO_FIELDS if halo else VOID_FIELDS
    n = confirm.BATCHES if halo else void_confirm.BATCHES
    rows = np.genfromtxt(path, names=True, delimiter=",", ndmin=1)
    if (
        rows.dtype.names != fields
        or not np.array_equal(rows["batch"], np.arange(n))
        or any(not np.isfinite(rows[k]).all() for k in fields)
    ):
        raise ValueError(f"Expected {n} complete, ordered, finite confirmation batches")

    # Differentiating a Gaussian half-line gives phi(z)/sd and z phi(z)/v.
    # A finite interval can contain contributions from both endpoints.
    anchor = (confirm.mesh()[0] if halo else void_confirm.mesh())[0]
    variance = 5 * anchor / 6
    first_max = 1 / np.sqrt(2 * np.pi * variance)
    second_max = (2 if halo else 1) / (np.sqrt(2 * np.pi * np.e) * variance)
    for prefix in ("",) if halo else ("void_", "turn_"):
        p = rows[prefix + "p"]
        if np.any((p < 0) | (p > 1)) or p.mean() <= 0:
            raise ValueError("Invalid confirmation probability")
        first = rows[prefix + "d1"]
        if (
            np.any(np.abs(first) > first_max + 1e-11)
            or (not halo and np.any(first > 0))
            or np.any(np.abs(rows[prefix + "d2"]) > second_max + 1e-11)
        ):
            raise ValueError("Derivative outside the conditional Gaussian range")
    if not halo and np.any(rows["turn_p"] > rows["void_p"]):
        raise ValueError("The stricter veto cannot increase the accepted fraction")
    return rows
