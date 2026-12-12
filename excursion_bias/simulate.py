"""Generate a compact, auditable table of independent simulation batches."""

from __future__ import annotations

import argparse
import csv
import json
import platform
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import scipy

from .estimators import projection, summarize
from .walks import monitoring_grid, record_maxima

EDGES = (0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 20)
STRIDES = (1, 2, 4)


@dataclass(frozen=True)
class Settings:
    batches: int = 8
    size: int = 4096
    seed: int = 20180612
    step: float = 0.01
    anchor: float = 0.125
    barrier: float = 1.686
    environment: float = 0.004

    def __post_init__(self):
        if self.batches < 2 or self.size < 1 or self.seed < 0:
            raise ValueError("Use >=2 batches, positive batch size and a nonnegative seed")
        if not 0 < self.anchor < EDGES[0] or not 0 < self.barrier < np.inf:
            raise ValueError("Require 0 < anchor < 0.5 and a positive finite barrier")
        projection(self.anchor, self.environment)


def run(cfg: Settings, destination: Path):
    """Stream the simulation to a fresh directory so earlier runs remain intact."""
    edges = (cfg.anchor, *EDGES)
    grid, indices = monitoring_grid(edges, cfg.step, max(STRIDES))
    destination.mkdir(exist_ok=False, parents=True)
    metadata = {
        "settings": asdict(cfg),
        "edges": edges,
        "strides": STRIDES,
        "nodes": len(grid),
        "rng": "PCG64",
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
    }
    (destination / "run.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf8"
    )
    streams = np.random.SeedSequence(cfg.seed).spawn(cfg.batches)
    with (destination / "batches.csv").open("w", encoding="utf8", newline="") as fp:
        writer = None
        for index, stream in enumerate(streams):
            rng = np.random.Generator(np.random.PCG64(stream))
            maxima, j = record_maxima(grid, indices, cfg.size, rng, STRIDES)
            a = rng.normal(0, np.sqrt(5 * cfg.anchor / 6), cfg.size)
            for m, stride in zip(maxima, STRIDES):
                table = summarize(m, j, a, cfg.anchor, cfg.barrier, cfg.environment)
                if writer is None:
                    writer = csv.writer(fp, lineterminator="\n")
                    writer.writerow(["batch", "stride", "lo", "hi", *table])
                for lo, hi, values in zip(edges[:-1], edges[1:], zip(*table.values())):
                    writer.writerow([index, stride, lo, hi, *values])
            if (index + 1) % 8 == 0 or index + 1 == cfg.batches:
                print(
                    f"{destination} | {index + 1}/{cfg.batches} batches | {len(grid)} nodes",
                    flush=True,
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "destination", type=Path, help="New directory for run.json and batches.csv"
    )
    for key, default in asdict(Settings()).items():
        parser.add_argument(f"--{key}", type=type(default), default=default)
    fields = vars(parser.parse_args())
    destination = fields.pop("destination")
    run(Settings(**fields), destination)


if __name__ == "__main__":
    main()
