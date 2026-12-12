"""Replay the three confirmation statistics to recover per-draw second moments."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import confirm, void_confirm
from .estimators import integrated
from .walks import record_maxima

SIZE = confirm.SIZE
HALO_BATCHES, HALO_SEED = confirm.BATCHES, confirm.SEED


def replay(task):
    """Compute mean and mean square of the raw curvature, before averaging paths."""
    kind, i, seed = task
    rng = np.random.Generator(np.random.PCG64(seed))
    if kind == "halo":
        grid, indices = confirm.mesh()
        maxima, _ = record_maxima(grid, indices, SIZE, rng, strides=(1,))
        _, _, d2 = integrated(maxima[0, 1:], 1.686, 5 * grid[0] / 6)
        values = {"halo": d2}
    else:
        limits, sd = void_confirm.limits(rng)
        values = {}
        for name, limit in zip(("void", "turn"), limits, strict=True):
            z = limit / sd
            density = np.exp(-0.5 * z**2)
            kernel = np.multiply(-z, density, out=np.zeros_like(z), where=density != 0)
            values[name] = kernel / np.sqrt(2 * np.pi) / sd**2
    return [(name, i, x.size, x.mean(), np.mean(x * x)) for name, x in values.items()]


def run(path, workers):
    tasks = []
    for kind, count, seed in [
        ("void", void_confirm.BATCHES, void_confirm.SEED),
        ("halo", HALO_BATCHES, HALO_SEED),
    ]:
        streams = np.random.SeedSequence(seed).spawn(count)
        tasks.extend((kind, i, stream) for i, stream in enumerate(streams))
    path.parent.mkdir(parents=True, exist_ok=True)
    with (
        path.open("x", newline="", encoding="ascii") as handle,
        ProcessPoolExecutor(max_workers=workers) as pool,
    ):
        table = csv.writer(handle, lineterminator="\n")
        table.writerow(["case", "batch", "n", "mean", "mean_square"])
        for i, rows in enumerate(pool.map(replay, tasks), 1):
            table.writerows(rows)
            if i % 8 == 0:
                handle.flush()
                print(f"{i}/{len(tasks)} tasks", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.path, args.workers)
