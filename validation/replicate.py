"""Fixed-design replication with independent streams and a different state update.

Generate a fresh directory with python -m validation.replicate runs/replication --workers 4.
The sampling code has no imports from the production solver. See docs/replication.md.
"""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.special import ndtr

SIZE = 32768
RUNS = {"halo": (128, 0xE8045FE1), "void": (64, 0xE8045FE2)}


def mesh(kind):
    if kind == "halo":
        return np.linspace(1 / 8, 1.5, 705)
    return np.geomspace(0.055, 20, 6401)


def paths(s, n, rng):
    """Store residual density and J. Sample the J innovation first."""
    j = np.sqrt(3 * s[0] / 8) * rng.standard_normal(n)
    y = (2 / 3) * j
    yield y
    r = s[:-1] / s[1:]
    mu = (1 + r + r**2) / 3
    m2 = (1 + r + r**2 + r**3 + r**4) / 5
    k = np.sqrt((15 / 8) * np.diff(s) / m2)
    # The innovation is triangular in the order J, delta.
    noise_y = k * np.sqrt(m2 - mu**2)
    for decay, sj, cross, sy in zip(r**2, k * m2, k * (mu - m2), noise_y, strict=True):
        g, h = rng.standard_normal((2, n))
        y = y + (1 - decay) * j + cross * g + sy * h
        j = decay * j + sj * g
        yield y


def lower_tail(cut, v):
    """Conditional probability and first two derivatives of A + shift <= cut."""
    z = cut / np.sqrt(v)
    density = np.exp(-0.5 * z**2) / np.sqrt(2 * np.pi * v)
    return np.stack((ndtr(z), -density, -cut * density / v))


def batch(kind, sequence, n=SIZE):
    rng = np.random.Generator(np.random.Philox(sequence))
    grid = mesh(kind)
    v = grid[0] * 5 / 6
    peak = np.full(n, -np.inf)
    if kind == "halo":
        for s, y in zip(grid, paths(grid, n, rng), strict=True):
            np.maximum(peak, y, out=peak)
            if s == 1:
                left = peak.copy()
        scores = lower_tail(1.686 - left, v) - lower_tail(1.686 - peak, v)
        return [scores]
    cuts = [np.full(n, -np.inf) for _ in range(2)]
    for y in paths(grid, n, rng):
        np.maximum(peak, y, out=peak)
        below = -2.81 - y
        for cut, c in zip(cuts, (1.686, 1.06), strict=True):
            np.maximum(cut, np.minimum(below, c - peak), out=cut)
    return [lower_tail(cut, v) for cut in cuts]


def _task(task):
    kind, i, seed = task
    tables = []
    for scores in batch(kind, seed):
        tables.append((*scores.mean(axis=1), (scores[2] ** 2).mean()))
    return kind, i, tables


def generate(root, workers):
    root.mkdir(parents=True, exist_ok=False)
    (root / "exits").mkdir()
    tasks = [
        (kind, i, seq)
        for kind, (count, seed) in RUNS.items()
        for i, seq in enumerate(np.random.SeedSequence(seed).spawn(count))
    ]
    with (
        (root / "confirmation.csv").open("x", newline="", encoding="ascii") as h,
        (root / "exits/check.csv").open("x", newline="", encoding="ascii") as v,
        (root / "path-moments.csv").open("x", newline="", encoding="ascii") as m,
        ProcessPoolExecutor(max_workers=workers) as pool,
    ):
        halo, void, moments = (csv.writer(f, lineterminator="\n") for f in (h, v, m))
        halo.writerow(("batch", "p", "d1", "d2"))
        void.writerow("batch void_p void_d1 void_d2 turn_p turn_d1 turn_d2".split())
        moments.writerow(("case", "batch", "n", "mean", "mean_square"))
        for kind, i, tables in pool.map(_task, tasks):
            if kind == "halo":
                halo.writerow((i, *tables[0][:3]))
                labels = ("halo",)
            else:
                void.writerow((i, *tables[0][:3], *tables[1][:3]))
                labels = ("void", "turn")
            for case, table in zip(labels, tables, strict=True):
                moments.writerow((case, i, SIZE, table[2], table[3]))
            if (i + 1) % 8 == 0:
                print(f"{kind} {i + 1}/{RUNS[kind][0]}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    generate(args.directory, args.workers)
