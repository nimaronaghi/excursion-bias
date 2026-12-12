"""Reconstruct paired void contrasts from compressed equal-size batch means."""

import argparse
import csv
import itertools
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.special import ndtr

from .bridges import bridge_tv_bound
from .exit_theory import brownian_exit
from .exits import CASES, CHANNELS, DEPTH, EDGES, HEIGHT, WALLS
from .void_run import COUNTS, MOMENTS, RUNS, STEP

BINS = np.array([0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20])
CONTRASTS = (("void", "lower"), ("turn", "void"), ("eds", "void"), ("coarse", "void"))


def read(root, run):
    root = Path(root)
    meta = json.loads((root / f"{run}.json").read_text(encoding="utf8"))
    seed, anchor = RUNS[run]
    if meta.get("seed") != seed or meta.get("engine") != "PCG64":
        raise ValueError("Unexpected random stream")
    if anchor is None:
        if not np.isclose(
            meta.get("tv_bound", np.nan),
            bridge_tv_bound(EDGES, DEPTH, HEIGHT),
            rtol=1e-10,
            atol=0,
        ):
            raise ValueError("Unexpected bridge settings")
    elif meta.get("anchor") != anchor or meta.get("step") != STEP:
        raise ValueError("Unexpected monitoring grid")
    batches = meta["batches"]
    size = meta["size"]
    if not isinstance(batches, int) or batches < 2 or not isinstance(size, int) or size < 1:
        raise ValueError("Expected at least two equal, nonempty batches")
    if (
        meta["depth"] != DEPTH
        or meta["height"] != HEIGHT
        or (run != "sharp" and meta["walls"] != [list(w) for w in WALLS])
    ):
        raise ValueError("Barrier settings disagree with the analytical comparison")
    data = np.genfromtxt(root / f"{run}.csv.gz", names=True, delimiter=",")
    fields = ["batch", "lo", "hi", *([] if run == "sharp" else MOMENTS), *COUNTS]
    if (
        data.dtype.names != tuple(fields)
        or data.size != batches * (len(EDGES) - 1)
        or any(not np.isfinite(data[field]).all() for field in fields)
    ):
        raise ValueError("Missing, incomplete or nonfinite batch data")
    data = data.reshape(batches, -1)
    if (
        meta["run"] != run
        or not np.array_equal(meta["edges"], EDGES)
        or not (data["lo"] == EDGES[:-1]).all()
        or not (data["hi"] == EDGES[1:]).all()
        or not (data["batch"] == np.arange(batches)[:, None]).all()
    ):
        raise ValueError("Inconsistent batch metadata")
    for field in COUNTS:
        counts = data[field]
        if (counts < 0).any() or (counts % 1).any() or (counts.sum(1) > size).any():
            raise ValueError("Each path may contribute at most one hit per channel")
    if np.any(data["void_hits"] > data["lower_hits"]) or np.any(
        data["repeat_hits"].cumsum(1) > data["lower_hits"].cumsum(1)
    ):
        raise ValueError("Void or repeat without a corresponding first lower crossing")
    if anchor is not None:
        for case in CASES:
            p = data[case + "_p"]
            if np.any(p < 0) or np.any(p.sum(1) > 1 + 1e-12):
                raise ValueError("Invalid first-exit probability")
        # The lower hit occurs at the same time for any surviving upper veto.
        if np.any(data["turn_p"] > data["void_p"] + 1e-13) or np.any(
            data["void_p"] > data["lower_p"] + 1e-13
        ):
            raise ValueError("Inconsistent ordering of nested lower exits")
    return data, size


def total(values, edges):
    """Rebin only by summing adjacent columns, with paths paired across bins."""
    indices = np.searchsorted(EDGES, edges)
    if np.any(np.diff(indices) <= 0) or not np.isin(edges, EDGES).all():
        raise ValueError("Use an increasing subset of the reported edges")
    return np.stack([values[..., i:j].sum(-1) for i, j in itertools.pairwise(indices)], axis=-1)


def moments(data, case, edges):
    return total(np.stack([data[f"{case}_{k}"] for k in ("p", "d1", "d2")]), edges)


def estimates(m):
    """Rows p, b1, b2 and corresponding batch influences."""
    mean = m.mean(axis=1)
    denom = np.where(mean[0] > 0, mean[0], np.nan)
    b = mean[1:] / denom
    influences = (m[1:] - b[:, None] * m[0]) / denom
    return np.vstack([mean[0], b]), np.concatenate([(m[0] - mean[0])[None], influences])


def se(influences):
    return influences.std(axis=-2, ddof=1) / np.sqrt(influences.shape[-2])


def contrast(first, reference):
    """Return fractional change of p and absolute changes of b1 and b2, paired."""
    a, ia = estimates(first)
    b, ib = estimates(reference)
    value = a - b
    influence = ia - ib
    p = np.where(b[0] > 0, b[0], np.nan)
    value[0] = a[0] / p - 1
    influence[0] = (ia[0] - (a[0] / p) * ib[0]) / p
    return value, se(influence)


def exact(edges, case):
    """Continuum sharp-k masses and unnormalized derivatives."""
    if case in ("halo", "lower", "repeat"):
        distance = {"halo": HEIGHT, "lower": DEPTH, "repeat": 3 * DEPTH}[case]
        s = np.asarray(edges, dtype=float)
        inv = np.zeros_like(s)
        np.divide(1, np.sqrt(s), out=inv, where=s > 0)
        z = distance * inv
        density = 2 * np.exp(-0.5 * z**2) * inv / np.sqrt(2 * np.pi)
        cdf = np.where(s > 0, 2 * ndtr(-z), 0.0)
        direction = 1 if case == "halo" else -1
        return np.diff(np.stack([cdf, direction * density, z * density * inv]))
    walls = {name: (d, c) for name, d, c, _ in WALLS}
    return np.array(brownian_exit(edges, *walls[case]))


def wilson(count, n):
    """Approximate two-sided 95% score interval for a binomial probability."""
    p = np.asarray(count) / n
    z = 1.96
    center = p + z**2 / (2 * n)
    half = z * np.sqrt((p * (1 - p) + z**2 / (4 * n)) / n)
    denom = 1 + z**2 / n
    return np.where(p == 0, 0, (center - half) / denom), np.where(
        p == 1, 1, (center + half) / denom
    )


def summarize(directory):
    """Validate every input and finish both computations before replacing any table."""
    directory = Path(directory)
    batches = {name: read(directory, name) for name in RUNS}
    with TemporaryDirectory(dir=directory) as tmp:
        staging = Path(tmp)
        _tables(staging, batches)
        for name in ("responses.csv", "histograms.csv"):
            (staging / name).replace(directory / name)


def _tables(directory, batches):
    grids = (BINS, [0, 20])
    with (directory / "responses.csv").open("w", newline="") as buf:
        table = csv.writer(buf, lineterminator="\n")
        table.writerow("run case lo hi p b1 b2 p_se b1_se b2_se".split())
        for run in ("top", "early", "sharp_exact"):
            if run != "sharp_exact":
                data, _ = batches[run]
            for edges in grids:
                samples = {}
                for case in ("halo", "lower", "void", "turn", "eds", "coarse"):
                    if run == "sharp_exact":
                        if case == "coarse":
                            continue
                        m = np.repeat(exact(edges, case)[:, None, :], 2, axis=1)
                    else:
                        m = moments(data, case, edges)
                    samples[case] = m
                    value, influence = estimates(m)
                    for j, (lo, hi) in enumerate(itertools.pairwise(edges)):
                        table.writerow([run, case, lo, hi, *value[:, j], *se(influence)[:, j]])
                if len(edges) == 2:
                    # Nested upper walls give a paired, disjoint population.
                    # Keep this cumulative to avoid unresolved tiny early bins.
                    rejected = samples["void"] - samples["turn"]
                    value, influence = estimates(rejected)
                    table.writerow(
                        [run, "extra_veto", *edges, *value[:, 0], *se(influence)[:, 0]]
                    )
                for a, b in CONTRASTS:
                    if a in samples:
                        value, error = contrast(samples[a], samples[b])
                        for j, (lo, hi) in enumerate(itertools.pairwise(edges)):
                            table.writerow(
                                [run, a + "_vs_" + b, lo, hi, *value[:, j], *error[:, j]]
                            )

    with (directory / "histograms.csv").open("w", newline="") as buf:
        table = csv.writer(buf, lineterminator="\n")
        table.writerow(
            "run case lo hi hits paths p p_se integrated_or_exact wilson_low wilson_high".split()
        )
        for run in ("sharp", "top", "early"):
            data, size = batches[run]
            n = len(data) * size
            for case in CHANNELS:
                hits = data[case + "_hits"].sum(0).astype(int)
                p = hits / n
                left, right = wilson(hits, n)
                if run == "sharp":
                    comparison = exact(EDGES, case)[0]
                elif case != "repeat":
                    comparison = data[case + "_p"].mean(0)
                else:
                    comparison = [""] * len(p)
                for j, (lo, hi) in enumerate(itertools.pairwise(EDGES)):
                    err = np.sqrt(p[j] * (1 - p[j]) / n)
                    table.writerow(
                        [
                            run,
                            case,
                            lo,
                            hi,
                            hits[j],
                            n,
                            p[j],
                            err,
                            comparison[j],
                            left[j],
                            right[j],
                        ]
                    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", default="results/exits")
    summarize(parser.parse_args().directory)
