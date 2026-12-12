"""Explore the dependence on the horizon, bin width and random seed."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from excursion_bias import confirm
from excursion_bias.bridges import bridge_counts
from excursion_bias.estimators import integrated
from excursion_bias.exits import DEPTH, EDGES, HEIGHT, ExitInterval, lower_moments
from excursion_bias.walks import monitoring_grid, record_maxima, residual_walk

SIZE = 32768
HORIZONS = np.arange(4, 41)
HALO_EDGES = np.arange(8, 19) / 10
# Keep the original output edges through 20 and refine around the halo zero.
ANCHOR = 0.0625
GRID, NODES = monitoring_grid(np.unique(np.r_[ANCHOR, EDGES[1:], HALO_EDGES, HORIZONS]), 0.0125)
PLANS = {
    "bridge": (64, 0xE8045FE3),
    "scan": (128, 0xE8045FE4),
    "decimation": (confirm.BATCHES, confirm.SEED),
}


def scan(rng, size):
    """Use the same residuals for all horizons, both walls and the halo bins."""
    variance = 5 * ANCHOR / 6
    cases = {"void": ExitInterval(size, DEPTH, HEIGHT), "turn": ExitInterval(size, DEPTH, 1.06)}
    maximum = np.full(size, -np.inf)
    last = None
    edges = frozenset(HALO_EDGES)
    horizons = frozenset(HORIZONS)
    for s, (x, _) in zip(GRID, residual_walk(GRID, size, rng), strict=True):
        for state in cases.values():
            state.update(x)
        if s <= HALO_EDGES[-1]:
            np.maximum(x, maximum, out=maximum)
        if s in edges:
            if last is not None:
                m = integrated(np.stack([last, maximum]), HEIGHT, variance)
                yield ("halo", s, *(a.mean() for a in m))
            last = maximum.copy()
        if s in horizons:
            for name, state in cases.items():
                yield (name, s, *lower_moments(state.lower, np.sqrt(variance)))


def batch(task):
    mode, seed, size = task
    if mode == "decimation":
        rng = np.random.Generator(np.random.PCG64(seed))
        grid, edges = confirm.mesh()
        maxima, _ = record_maxima(grid, edges, size, rng, strides=(1, 2))
        return [
            (label, 1.5, *(a.mean() for a in integrated(m[1:], HEIGHT, 5 * grid[0] / 6)))
            for label, m in zip(("fine", "half"), maxima, strict=True)
        ]
    rng = np.random.Generator(np.random.Philox(seed))
    if mode == "bridge":
        return [bridge_counts(EDGES, DEPTH, HEIGHT, size, rng).sum(1)]
    return list(scan(rng, size))


def simulate(directory, workers):
    directory.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for name, (count, seed) in PLANS.items():
            streams = np.random.SeedSequence(seed).spawn(count)
            fields = "halo lower void repeat" if name == "bridge" else "case S p d1 d2"
            with (directory / f"{name}.csv").open("x", encoding="ascii", newline="") as f:
                writer = csv.writer(f, lineterminator="\n")
                writer.writerow(["batch", *fields.split()])
                for i, rows in enumerate(pool.map(batch, [(name, s, SIZE) for s in streams])):
                    writer.writerows((i, *row) for row in rows)
                    if (i + 1) % 16 == 0:
                        print(f"{name}: {i + 1}/{count}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    simulate(args.directory, args.workers)
