"""Turn independent batch means into estimates, paired errors and covariance."""

from __future__ import annotations

import argparse
import csv
import itertools
import json
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.special import ndtr

from .certificate import missed_cdf_bound
from .simulate import EDGES, STRIDES, Settings
from .theory import predictions
from .walks import monitoring_grid


class Estimate(NamedTuple):
    value: np.ndarray
    influence: np.ndarray  # shape (batches, bins), centered in each column

    @property
    def se(self):
        return self.influence.std(axis=0, ddof=1) / np.sqrt(len(self.influence))

    def minus(self, other):
        return Estimate(self.value - other.value, self.influence - other.influence)


def ratio(numerator, weights):
    """Ratio of means with a batch-level delta-method standard error."""
    weight = np.mean(weights, axis=0)
    if np.any(weight <= 0):
        raise ValueError("Empty crossing bin. Increase batch size or number of batches.")
    value = np.mean(numerator, axis=0) / weight
    return Estimate(value, (numerator - weights * value) / weight)


def _read(path):
    data = json.loads((path / "run.json").read_text(encoding="utf8"))
    cfg = Settings(**data["settings"])
    rows = np.genfromtxt(path / "batches.csv", names=True, delimiter=",")
    edges = np.array([cfg.anchor, *EDGES])
    grid, locations = monitoring_grid(edges, cfg.step, max(STRIDES))
    n = len(edges) - 1
    if (
        data["rng"] != "PCG64"
        or rows.dtype.names
        != (
            "batch",
            "stride",
            "lo",
            "hi",
            "p",
            "d1",
            "d2",
            "sample_p",
            "sample_d1",
            "sample_d2",
            "env_d1",
            "env_d2",
        )
        or data["edges"] != edges.tolist()
        or data["nodes"] != len(grid)
        or data["strides"] != list(STRIDES)
        or rows.size != cfg.batches * len(STRIDES) * n
    ):
        raise ValueError("Incomplete run or incompatible mesh")
    rows = rows.reshape(cfg.batches, len(STRIDES), n)
    if (
        not np.all(rows["batch"] == np.arange(cfg.batches)[:, None, None])
        or not np.all(rows["stride"] == np.array(STRIDES)[None, :, None])
        or not np.all(rows["lo"] == edges[:-1])
        or not np.all(rows["hi"] == edges[1:])
        or any(not np.isfinite(rows[key]).all() for key in rows.dtype.names)
    ):
        raise ValueError("Invalid batch data or ordering")
    for key in ("p", "sample_p"):
        mass = rows[key]
        if np.any(mass < 0) or np.any(mass.sum(axis=-1) > 1 + 1e-12):
            raise ValueError("First-hit bin masses must sum to at most one")
    counts = rows["sample_p"] * cfg.size
    if not np.allclose(counts, np.rint(counts), atol=1e-8, rtol=0):
        raise ValueError("Sampled hits disagree with the reported batch size")
    return cfg, rows, edges, grid, locations


def save_table(path, columns):
    with path.open("w", encoding="utf8", newline="") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(columns)
        for row in zip(*columns.values(), strict=True):
            w.writerow([f"{x:.12g}" for x in row])


def analyze(path: Path):
    """Rebuild both tables for a single completed run."""
    cfg, rows, edges, grid, locations = _read(path)
    b = cfg.barrier
    # The first edge is also monitored. Its tiny exceedance probability is
    # separate from the (anchor,0.5] bin. Only report common bins above 0.5.
    out = {"lo": edges[1:-1], "hi": edges[2:]}
    fine = rows[:, 0]
    influence = {}
    for col in ("p", "d1", "d2"):
        name = col.replace("d", "b")

        def estimate(r, prefix="", col=col):
            num = r[prefix + col][:, 1:]
            den = np.ones_like(num) if col == "p" else r[prefix + "p"][:, 1:]
            return ratio(num, den)

        val = estimate(fine)
        sample = estimate(fine, "sample_")
        diff = val.minus(sample)
        out[name] = val.value
        out[f"{name}_se"] = val.se
        influence[name] = val.influence
        out[f"sample_{name}"] = sample.value
        out[f"sample_{name}_se"] = sample.se
        out[f"paired_{name}_se"] = diff.se
        if col != "p":
            env = ratio(fine["env_" + col][:, 1:], fine["p"][:, 1:])
            out[f"environment_{name}"] = env.value
            out[f"environment_{name}_se"] = env.se
        for i, stride in enumerate(STRIDES[1:], 1):
            change = val.minus(estimate(rows[:, i]))
            out[f"fine_minus_x{stride}_{name}"] = change.value
            out[f"fine_minus_x{stride}_{name}_se"] = change.se

    for model in ("sharp-k", "upcrossing", "hertz"):
        for key, pred in zip(("p", "b1", "b2"), predictions(EDGES, b, model)):
            out[f"{model}_{key}"] = pred

    # Cumulative probability includes hits at the initial node.
    cdf = np.cumsum(fine["p"], axis=1)[:, 1:] + ndtr(-b / np.sqrt(cfg.anchor))
    out["cdf"] = cdf.mean(axis=0)
    out["cdf_se"] = cdf.std(axis=0, ddof=1) / np.sqrt(cfg.batches)
    out["cdf_miss_bound"] = missed_cdf_bound(grid, b)[locations[2:]]
    save_table(path / "summary.csv", out)
    labels = [
        f"{name}_{lo:g}_{hi:g}" for name in influence for lo, hi in itertools.pairwise(EDGES)
    ]
    stacked = np.concatenate(list(influence.values()), axis=1)
    cov = np.cov(stacked, rowvar=False) / cfg.batches
    save_table(path / "covariance.csv", dict(zip(labels, cov.T)))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    analyze(parser.parse_args().directory)
