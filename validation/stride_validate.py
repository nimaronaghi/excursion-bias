"""Validate the monitored collapse-veto law on the production stride-four grid.

Run from the repository root with python -m validation.stride_validate.
Use --followup to select the larger, independent follow-up sample.
This uses the production grid and event dates but no production state update.
"""

import argparse
import csv
from contextlib import nullcontext
from pathlib import Path

import numpy as np

from excursion_bias.exits import EDGES
from excursion_bias.walks import monitoring_grid
from validation.dense import ANCHOR, BATCHES, SIZE, STEP, VARIANCE, probabilities

SEED = 0xE8045FE5
FOLLOWUP_SEED = 0xE8045FE6
REPEATS = 16
HEADER = ("batch", "p", "d1", "d2", "single_p", "single_d1", "multiple_p", "multiple_d1")


def direct(paths, random):
    """Use explicit first-hit dates for the first intercept, then check its cutoff."""
    size = paths.shape[1]
    offsets = random.normal(0, np.sqrt(VARIANCE), size=(REPEATS, size))
    full = paths + offsets[0]
    hit = (full <= -2.81) | (full >= 1.686)
    first = np.argmax(hit, axis=0)
    # If there is no hit, argmax is zero and that value is inside the walls.
    accepted = full[first, np.arange(size)] <= -2.81
    maximum = np.maximum.accumulate(paths, axis=0)
    cutoff = np.minimum(-2.81 - paths, 1.686 - maximum).max(axis=0)
    events = offsets <= cutoff
    if not np.array_equal(accepted, events[0]):
        raise AssertionError("First exit and conditional cutoff disagree")
    # The 16 draws for each residual column share a trajectory. Average first
    # and estimate errors across independent batches throughout.
    score = events * offsets / VARIANCE
    return [accepted.mean(), score[0].mean(), events.mean(), score.mean()]


def generate(seed, batches):
    grid, edges = monitoring_grid(np.r_[ANCHOR, EDGES[1:]], 0.0125, stride=4)
    coarse = grid[::4]
    if len(coarse) != 160 or not np.array_equal(coarse[edges[1:] // 4], EDGES[1:]):
        raise ValueError("Expected 160 nodes including each output edge")
    small = np.minimum.outer(coarse, coarse)
    large = np.maximum.outer(coarse, coarse)
    covariance = (5 * small - small**3 / large**2) / 4
    matrix = np.linalg.cholesky(covariance - VARIANCE)
    residual, offset = [
        np.random.Generator(np.random.Philox(s)) for s in np.random.SeedSequence(seed).spawn(2)
    ]
    print(f"Seed {seed:#x}, {len(coarse)} nodes, {batches} batches, {SIZE} paths each")
    for _ in range(batches):
        paths = matrix @ residual.standard_normal((len(coarse), SIZE))
        shift = probabilities(coarse, paths)[1]
        d1 = shift @ np.array([1, -8, 0, 8, -1]) / (12 * STEP)
        d2 = shift @ np.array([-1, 16, -30, 16, -1]) / (12 * STEP**2)
        yield [shift[2], d1, d2, *direct(paths, offset)]


def se(influence):
    return np.std(influence, ddof=1) / np.sqrt(len(influence))


def collect(seed, batches, output):
    """Optionally store the pre-ratio batch means at a new path."""
    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x", encoding="ascii", newline="") if output else nullcontext() as fp:
        if fp:
            writer = csv.writer(fp, lineterminator="\n")
            writer.writerow(HEADER)
        values = []
        for index, row in enumerate(generate(seed, batches)):
            values.append(row)
            if fp:
                writer.writerow([index, *row])
    print("First-intercept exit dates and cutoff membership agreed on every path.")
    return np.array(values)


def read(path, batches):
    """Validate batch structure and the discrete sampled probabilities."""
    with path.open(encoding="ascii", newline="") as stream:
        reader = csv.reader(stream)
        if tuple(next(reader, ())) != HEADER:
            raise ValueError("Unexpected stride table header")
        rows = np.array(list(reader), dtype=float)
    if (
        rows.shape != (batches, len(HEADER))
        or not np.isfinite(rows).all()
        or not np.array_equal(rows[:, 0], np.arange(batches))
    ):
        raise ValueError("Expected complete, finite batches in order")
    masses = rows[:, [1, 4, 6]]
    if np.any((masses < 0) | (masses > 1)) or np.any(masses.mean(axis=0) == 0):
        raise ValueError("Invalid probability or no qualifying events")
    counts = masses[:, 1:] * [SIZE, REPEATS * SIZE]
    if np.any(counts % 1) or np.any(counts[:, 0] > counts[:, 1]):
        raise ValueError("Inconsistent sampled counts")
    return rows[:, 1:]


def summary(values):
    with Path("results/exits/responses.csv").open(encoding="ascii") as stream:
        ref = next(
            row
            for row in csv.DictReader(stream)
            if [row[k] for k in ("run", "case", "lo", "hi")] == ["top", "coarse", "0", "20"]
        )
    p, d1, d2, single_p, single_d, multi_p, multi_d = values.T
    stats = {}
    for method, masses, numerator, quantity in [
        ("dense", p, None, "p"),
        ("dense", p, d1, "b1"),
        ("dense", p, d2, "b2"),
        ("single", single_p, None, "p"),
        ("single", single_p, single_d, "b1"),
        ("multiple", multi_p, None, "p"),
        ("multiple", multi_p, multi_d, "b1"),
    ]:
        if numerator is None:
            value = masses.mean()
            influence = masses - value
        else:
            value = numerator.mean() / masses.mean()
            influence = (numerator - masses * value) / masses.mean()
        error = se(influence)
        target = float(ref[quantity])
        reference_error = float(ref[quantity + "_se"])
        z = (value - target) / np.hypot(error, reference_error)
        print(
            f"{method:8} {quantity}: {value:+.9f} +/- {error:.9f} "
            f"vs {target:+.9f} +/- {reference_error:.9f} z={z:+.3f}"
        )
        if method == "dense":
            stats[quantity] = (value, influence)
        else:
            dense, paired = stats[quantity]
            diff, uncertainty = value - dense, se(influence - paired)
            print(
                f"  paired minus dense: {diff:+.9f} +/- {uncertainty:.9f} "
                f"z={diff / uncertainty:+.3f}"
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--followup", action="store_true", help="Use 512 new batches")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--output", type=Path, help="Save batch means to this new path")
    group.add_argument("--report", type=Path, help="Read stored batch means instead of drawing")
    args = parser.parse_args()
    seed, batches = (FOLLOWUP_SEED, 2 * BATCHES) if args.followup else (SEED, BATCHES)
    if args.report:
        summary(read(args.report, batches))
    else:
        summary(collect(seed, batches, args.output))


if __name__ == "__main__":
    main()
