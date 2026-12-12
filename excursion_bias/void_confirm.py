"""Independent fixed-horizon run to check the two signs identified in the scan."""

import argparse
import csv
from pathlib import Path

import numpy as np

from .exits import DEPTH, HEIGHT, ExitInterval, lower_moments
from .walks import residual_walk

BATCHES, SIZE, SEED = 64, 32768, 594163


def mesh():
    return np.geomspace(0.055, 20, 6401)


def limits(rng):
    grid = mesh()
    sd = np.sqrt(5 * grid[0] / 6)
    states = [ExitInterval(SIZE, DEPTH, c) for c in (HEIGHT, 1.06)]
    for x, _ in residual_walk(grid, SIZE, rng):
        for state in states:
            state.update(x)
    return [state.lower for state in states], sd


def batch(rng):
    cutoffs, sd = limits(rng)
    return [v for limit in cutoffs for v in lower_moments(limit, sd)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    path = parser.parse_args().destination
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("x", newline="", encoding="ascii") as buf:
        table = csv.writer(buf, lineterminator="\n")
        table.writerow("batch void_p void_d1 void_d2 turn_p turn_d1 turn_d2".split())
        for i, seq in enumerate(np.random.SeedSequence(SEED).spawn(BATCHES)):
            table.writerow([i, *batch(np.random.Generator(np.random.PCG64(seq)))])
            buf.flush()
            if (i + 1) % 8 == 0:
                print(f"{i + 1}/{BATCHES}", flush=True)


if __name__ == "__main__":
    main()
