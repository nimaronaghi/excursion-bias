"""Calculate the exploratory checks from the stored per-batch tables."""

import argparse
from pathlib import Path

import numpy as np

from excursion_bias.exits import CHANNELS, HEIGHT
from excursion_bias.theory import predictions
from excursion_bias.void_stats import exact, read

from .diagnostics import HALO_EDGES, HORIZONS, PLANS, SIZE


def data(path):
    return np.genfromtxt(path, names=True, delimiter=",", dtype=None, encoding="ascii")


def dispersion(path):
    """Variance of batch means relative to the path variance divided by batch size."""
    table = data(path)
    result = {}
    for case in ("halo", "void", "turn"):
        subset = table[table["case"] == case]
        n = subset["n"].sum()
        if not len(subset) or not np.all(subset["n"] == SIZE):
            raise ValueError("Expected equal-size batches")
        variance = (subset["mean_square"].mean() - subset["mean"].mean() ** 2) * n / (n - 1)
        result[case] = subset["mean"].var(ddof=1) * SIZE / variance
    return result


def bridges(root):
    original, size = read(root / "exits", "sharp")
    fresh = data(root / "diagnostics/bridge.csv")
    if size != SIZE or len(fresh) != PLANS["bridge"][0] or len(fresh) != len(original):
        raise ValueError("Expected matching Brownian sample sizes")
    n = len(fresh) * size
    for case in CHANNELS:
        p = exact([0, 20], case)[0, 0]
        counts = np.array([original[case + "_hits"].sum(), fresh[case].sum()], dtype=int)
        yield case, counts, (counts - n * p) / np.sqrt(n * p * (1 - p))


def curve(rows, case, endpoints, batches):
    subset = rows[rows["case"] == case].reshape(batches, -1)
    if not (
        np.array_equal(subset["S"][0], endpoints)
        and np.all(subset["S"] == endpoints)
        and np.all(subset["batch"] == np.arange(batches)[:, None])
        and np.all((subset["p"] > 0) & (subset["p"] <= 1))
        and np.all(np.isfinite(subset["d2"]))
    ):
        raise ValueError("Invalid grid, batches or moments")
    p = subset["p"].mean(0)
    b = subset["d2"].mean(0) / p
    return b, (subset["d2"] - b * subset["p"]) / p


def se(influence):
    return influence.std(0, ddof=1) / np.sqrt(len(influence))


def decimation(root):
    table = data(root / "diagnostics/decimation.csv")
    count = PLANS["decimation"][0]
    a, ia = curve(table, "fine", [1.5], count)
    b, ib = curve(table, "half", [1.5], count)
    return (a - b)[0], se(ia - ib)[0]


def scans(root):
    table = data(root / "diagnostics/scan.csv")
    count = PLANS["scan"][0]
    for case in ("halo", "void", "turn"):
        edges = HALO_EDGES[1:] if case == "halo" else HORIZONS
        x = (edges + HALO_EDGES[:-1]) / 2 if case == "halo" else edges
        b, influence = curve(table, case, edges, count)
        yield case, x, b, se(influence)


def zero(x, y):
    """First descending zero of the linear interpolant, if bracketed."""
    for i in np.flatnonzero((y[:-1] > 0) & (y[1:] <= 0)):
        return x[i] + (x[i + 1] - x[i]) * y[i] / (y[i] - y[i + 1])
    return np.nan


def report(root):
    for directory in (root, root / "replication"):
        for case, ratio in dispersion(directory / "path-moments.csv").items():
            print(f"{directory} {case}: variance ratio {ratio:.5f}")
    for case, counts, z in bridges(root):
        print(f"bridge {case} totals {counts}, z {z}")
    difference, error = decimation(root)
    print(f"halo fine minus half {difference:+.8f} +/- {error:.8f}")
    for case, x, y, error in scans(root):
        print(f"{case} interpolated zero {zero(x, y):.4f}")
        if case == "halo":
            rice = predictions(HALO_EDGES, HEIGHT, "upcrossing")[2]
            print(f"Rice interpolated zero {zero(x, rice):.4f}")
        for t, value, err in zip(x, y, error, strict=True):
            print(f"{t:5.2f} {value:+.6f} +/- {err:.6f}")


def plot(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from excursion_bias.plates import BLUE, INK, ORANGE, STYLE, WIDTH, heading, save

    with plt.rc_context(STYLE):
        fig, (left, right) = plt.subplots(1, 2, figsize=(WIDTH, 2.95))
        fig.subplots_adjust(left=0.09, right=0.98, top=0.88, bottom=0.17, wspace=0.32)
        heading(left, "a", "Halo bins of width 0.1")
        heading(right, "b", "Cumulative void response")
        for ax in (left, right):
            ax.axhline(0, lw=0.75, ls=":", color=INK)
        left.set(
            xlim=(0.8, 1.8),
            xlabel=r"Bin midpoint in $S$",
            ylabel=r"Quadratic bias, $b_2^{\rm L}$",
        )
        right.set(xlim=(10, 40), xlabel=r"Variance horizon, $T$", ylim=(-0.165, 0.20))
        right.axvline(20, color=INK, lw=0.8, ls=":", zorder=0)
        for case, x, y, err in scans(root):
            if case == "halo":
                rice = predictions(HALO_EDGES, HEIGHT, "upcrossing")[2]
                left.errorbar(
                    x,
                    y,
                    1.96 * err,
                    fmt="o-",
                    ms=3,
                    color=BLUE,
                    mfc="white",
                    capsize=1.3,
                    label="First crossing",
                )
                left.plot(
                    x, rice, "^--", ms=3.5, color=ORANGE, mfc="white", label="All upcrossings"
                )
            else:
                color, style, name = (
                    (BLUE, "-", "Collapse") if case == "void" else (ORANGE, "--", "Turnaround")
                )
                right.fill_between(
                    x, y - 1.96 * err, y + 1.96 * err, alpha=0.22, color=color, linewidth=0
                )
                right.plot(x, y, ls=style, color=color, label=name)
                right.plot(20, y[x == 20], "o", ms=4.2, color=color, mfc="white")
        for ax in (left, right):
            ax.legend(loc="upper right")
        save(fig, root / "diagnostics", "horizons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=Path("results"))
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    report(args.root)
    if args.plot:
        plot(args.root)
