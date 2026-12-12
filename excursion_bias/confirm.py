"""Independent follow-up on the sign of the quadratic response in (1, 1.5]."""

import argparse
from pathlib import Path

import numpy as np

from .analyze import save_table
from .estimators import integrated
from .walks import record_maxima

BATCHES, SIZE, SEED = 128, 32768, 702019


def mesh():
    """Uniform step 1/512. Monitor from 1/8 and include both bin endpoints."""
    return np.arange(64, 769) / 512, np.array([0, 448, 704])


def run(path: Path, batches=BATCHES, size=SIZE, seed=SEED):
    if batches < 2 or size < 1:
        raise ValueError("Need at least two nonempty batches")
    path.parent.mkdir(exist_ok=True, parents=True)
    if path.exists():
        raise FileExistsError(path)
    grid, indices = mesh()
    results = []
    for i, stream in enumerate(np.random.SeedSequence(seed).spawn(batches)):
        rng = np.random.Generator(np.random.PCG64(stream))
        m, _ = record_maxima(grid, indices, size, rng, strides=(1,))
        p, d1, d2 = integrated(m[0, 1:], 1.686, 5 * grid[0] / 6)
        results.append((i, p.mean(), d1.mean(), d2.mean()))
        if (i + 1) % 16 == 0:
            print(f"Confirmation | {i + 1}/{batches}", flush=True)
    save_table(path, dict(zip(("batch", "p", "d1", "d2"), np.array(results).T)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, help="Fresh output CSV for 128 independent batches")
    run(parser.parse_args().file)
