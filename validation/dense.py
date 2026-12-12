"""Independent, dense-covariance check of three first-crossing responses.

Generate the reference ensemble with python -m validation.dense runs/dense.csv.
Inspect a saved table with python -m validation.dense --report runs/dense.csv.
This module intentionally imports no production solver or analysis routine.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.special import ndtr

ANCHOR = 0.0625
VARIANCE = 0.82 * ANCHOR
SEED = 28314657
BATCHES = 256
SIZE = 8192
STEP = 0.002
SHIFTS = STEP * np.arange(-2, 3)
CASES = ("halo", "void", "turn")
HEADER = ("batch", "case", "minus_2h", "minus_h", "zero", "plus_h", "plus_2h")


def factor():
    """Construct the residual covariance from the full two-point function."""
    grid = np.unique(np.r_[np.geomspace(ANCHOR, 20, 127), 1.0, 1.5])
    small = np.minimum.outer(grid, grid)
    large = np.maximum.outer(grid, grid)
    covariance = (5 * small - small**3 / large**2) / 4
    # Subtract the same scalar from every entry, including off-diagonals.
    # No regularization is allowed. A nonpositive residual must fail here.
    return grid, np.linalg.cholesky(covariance - VARIANCE)


def probabilities(grid, paths):
    """Return mean probabilities at five shifts for each of three path events."""
    peaks = np.maximum.accumulate(paths, axis=0)
    high, low = peaks[np.searchsorted(grid, [1.5, 1.0])]
    shifts = SHIFTS[:, None]
    scale = np.sqrt(VARIANCE)
    # A hit by 1.5 minus a hit by 1 selects first hits in (1, 1.5].
    halo = ndtr((high - 1.686 + shifts) / scale) - ndtr((low - 1.686 + shifts) / scale)
    result = [halo.mean(axis=1)]
    for height in (1.686, 1.06):
        # At each j, require a lower hit there and no earlier upper hit.
        # The union of these half-lines is the one with largest endpoint.
        cutoff = np.minimum(-2.81 - paths, height - peaks).max(axis=0)
        result.append(ndtr((cutoff - shifts) / scale).mean(axis=1))
    return np.stack(result)


def generate(path: Path):
    """Store raw shift means as round-trippable doubles. Never append or replace."""
    path.parent.mkdir(parents=True, exist_ok=True)
    grid, matrix = factor()
    rng = np.random.Generator(np.random.Philox(SEED))
    with path.open("x", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(HEADER)
        for i in range(BATCHES):
            paths = matrix @ rng.standard_normal((len(grid), SIZE))
            for case, values in zip(CASES, probabilities(grid, paths), strict=True):
                writer.writerow([i, case, *values])
            if (i + 1) % 32 == 0:
                stream.flush()
                print(f"Dense check | {i + 1}/{BATCHES} batches", flush=True)


def read(path: Path):
    """Check structure, probability range and the nested upper barriers."""
    with path.open(encoding="ascii", newline="") as stream:
        rows = csv.reader(stream)
        if tuple(next(rows, ())) != HEADER:
            raise ValueError("Unexpected dense table header")
        values = np.empty((BATCHES, len(CASES), 5))
        for i in range(BATCHES):
            for j, case in enumerate(CASES):
                row = next(rows, [])
                if len(row) != len(HEADER) or row[:2] != [str(i), case]:
                    raise ValueError(f"Expected batch {i}, case {case}, and five means")
                values[i, j] = [float(value) for value in row[2:]]
        if next(rows, None) is not None:
            raise ValueError("Unexpected extra data")
    if not np.all((values >= 0) & (values <= 1)):
        raise ValueError("Expected finite probabilities between zero and one")
    if np.any(values[:, 2] > values[:, 1]):
        raise ValueError("Turnaround must be a subset of collapse")
    return values


def summarize(values):
    """Difference paired shifts, then estimate ratios and batch-level errors."""
    mass = values[:, :, 2]
    p = mass.mean(axis=0)
    if len(values) < 2 or np.any(p <= 0):
        raise ValueError("Need two or more batches and nonzero pooled probabilities")
    d2 = values @ np.array([-1, 16, -30, 16, -1]) / (12 * STEP**2)
    b2 = d2.mean(axis=0) / p
    influence = (d2 - mass * b2) / p
    se = influence.std(axis=0, ddof=1) / np.sqrt(len(values))
    narrow = values[:, :, 1:4] @ np.array([1, -2, 1]) / STEP**2
    b2_three = narrow.mean(axis=0) / p
    return np.column_stack((p, b2, se, b2_three))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path, help="CSV of paired batch probabilities")
    parser.add_argument("--report", action="store_true", help="Only read and summarize")
    args = parser.parse_args()
    if not args.report:
        generate(args.path)
    print("case   probability    b2_five      b2_se      b2_three")
    for case, row in zip(CASES, summarize(read(args.path)), strict=True):
        print(f"{case:6s}", " ".join(f"{v: .9f}" for v in row))


if __name__ == "__main__":
    main()
