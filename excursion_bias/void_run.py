"""Generate independent batches for the void calculation, keeping bin statistics only."""

import argparse
import csv
import gzip
import io
import itertools
import json
import platform
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import scipy

from .exits import CASES, CHANNELS, DEPTH, EDGES, HEIGHT, WALLS, correlated_batch

MOMENTS = [f"{name}_{key}" for name in CASES for key in ("p", "d1", "d2")]
COUNTS = [f"{name}_hits" for name in CHANNELS]
STEP = 0.0125
RUNS = {
    "top": (800193, 0.0625),
    "early": (607721, 0.03125),
    "sharp": (435743, None),
}


def _draw(task):
    anchor, size, seq = task
    rng = np.random.Generator(np.random.PCG64(seq))
    if anchor:
        m, hits = correlated_batch(size, rng, anchor=anchor, step=STEP)
        return m.reshape(len(MOMENTS), -1), hits
    from .bridges import bridge_counts

    return np.empty((0, len(EDGES) - 1)), bridge_counts(EDGES, DEPTH, HEIGHT, size, rng)


def _batches(anchor, size, streams, workers):
    tasks = ((anchor, size, seq) for seq in streams)
    if workers == 1:
        yield from map(_draw, tasks)
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            yield from pool.map(_draw, tasks)


def simulate(directory, run, batches, size, workers=1):
    if batches < 2 or size < 1:
        raise ValueError("Need at least two batches of positive size")
    seed, anchor = RUNS[run]
    output = Path(directory)
    output.mkdir(exist_ok=True, parents=True)
    if (output / f"{run}.json").exists():
        raise FileExistsError(output / f"{run}.json")
    meta = {
        "run": run,
        "seed": seed,
        "size": size,
        "batches": batches,
        "depth": DEPTH,
        "height": HEIGHT,
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "python": platform.python_version(),
        "engine": "PCG64",
        "edges": EDGES.tolist(),
    }
    if anchor:
        meta.update(anchor=anchor, step=STEP, walls=WALLS)
    else:
        from .bridges import bridge_tv_bound

        meta.update(tv_bound=bridge_tv_bound(EDGES, DEPTH, HEIGHT))
    with (
        (output / f"{run}.csv.gz").open("xb") as raw,
        gzip.GzipFile(mode="wb", fileobj=raw, mtime=0, compresslevel=6) as stream,
        io.TextIOWrapper(stream, encoding="ascii", newline="") as buf,
    ):
        table = csv.writer(buf, lineterminator="\n")
        columns = (MOMENTS if anchor else []) + COUNTS
        table.writerow(["batch", "lo", "hi", *columns])
        streams = np.random.SeedSequence(seed).spawn(batches)
        for i, (moments, hits) in enumerate(_batches(anchor, size, streams, workers)):
            if hits.shape != (len(CHANNELS), len(EDGES) - 1):
                raise ValueError("Unexpected sampler shape")
            for j, (lo, hi) in enumerate(itertools.pairwise(EDGES)):
                table.writerow([i, lo, hi, *moments[:, j], *hits[:, j]])
            if (i + 1) % 16 == 0:
                print(f"{run} {i + 1}/{batches}", flush=True)
    with (output / f"{run}.json").open("x", encoding="utf8") as handle:
        json.dump(meta, handle, indent=2)
        handle.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory")
    parser.add_argument("run", choices=RUNS)
    parser.add_argument("--size", type=int, default=4096, help="paths per batch")
    parser.add_argument("--batches", type=int, default=8)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    simulate(args.directory, args.run, args.batches, args.size, args.workers)


if __name__ == "__main__":
    main()
