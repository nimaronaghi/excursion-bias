"""First-crossing plates. Save plotting parameters separately from the simulation."""

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import AutoMinorLocator

from .display_walks import crossing, paths
from .exits import DEPTH, EDGES, HEIGHT
from .theory import predictions
from .void_stats import exact, read, se, wilson

WIDTH = 180 / 25.4
INK, BLUE, ORANGE, VIOLET = "#151d28", "#006888", "#ba4218", "#665293"
PALE = "#e3eff3"
VARIANCE = r"Variance, $S=\sigma^2$"
STYLE = {
    "font.family": "STIXGeneral",
    "mathtext.fontset": "stix",
    "font.size": 9,
    "axes.labelsize": 10,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.7,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "lines.linewidth": 1.25,
    "legend.fontsize": 8.5,
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "pdf.use14corefonts": False,
    "axes.unicode_minus": True,
    "savefig.facecolor": "white",
    "path.simplify": False,
}


def save(fig, root, name):
    """Keep axes, text, selected trajectories and all data marks vector in PDF."""
    fig.savefig(root / (name + ".pdf"), dpi=600, metadata={"CreationDate": None})
    fig.savefig(root / (name + ".png"), dpi=400)
    plt.close(fig)


def heading(ax, letter, title):
    ax.set_title(r"$\mathbf{(" + letter + r")}$  " + title, loc="left", pad=5, fontsize=10)


def variance(ax):
    ax.set_xlim(0, 20)
    ax.set_xticks(range(0, 21, 4))
    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.set_xlabel(VARIANCE)


def highlight(ax, grid, y, lw):
    ax.plot(
        grid,
        y,
        color=INK,
        lw=lw,
        zorder=4,
        path_effects=[pe.Stroke(linewidth=lw + 1.1, foreground="white"), pe.Normal()],
    )


def mark(ax, t, y, label, text_position, color=ORANGE, marker="o"):
    ax.plot(t, y, marker, ms=5.7, color=color, mec="white", mew=0.9, zorder=6)
    ax.annotate(
        label,
        (t, y),
        xytext=text_position,
        ha="center",
        va="center",
        fontsize=9,
        zorder=7,
        color=INK,
        bbox={"fc": "white", "ec": "none", "alpha": 0.95, "pad": 1.3},
        arrowprops={"arrowstyle": "->", "color": INK, "lw": 0.85, "shrinkB": 3.6},
    )


def ensemble(ax, top, void):
    grid, yy = paths(top, 3203 if void else 1729)
    y = yy[:, ((50, 94) if void else (181, 141))[top]]
    barrier = -DEPTH if void else HEIGHT
    j, t = crossing(grid, y, barrier)
    if void and max(y[:j]) >= HEIGHT:
        raise ValueError("Illustrated walk violated the cloud veto")
    ax.set_ylim(-12, 12)
    ax.set_yticks([-12, -8, -4, 0, 4, 8, 12])
    ax.yaxis.set_minor_locator(AutoMinorLocator(4))
    ax.set_rasterization_zorder(0)
    ax.plot(grid, yy, color="#345876", lw=0.4, alpha=0.14 if top else 0.038, zorder=-1)
    for level, label, color in [
        (HEIGHT, r"$\delta_c=1.686$", ORANGE),
        (-DEPTH, r"$\delta_v=-2.81$", BLUE),
    ]:
        if level < 0 and not void:
            continue
        ax.axhline(level, color=color, ls=(0, (6, 2)) if level > 0 else (0, (2, 1.5)), lw=1.0)
        ax.text(
            19.35,
            level,
            label,
            ha="right",
            va="center",
            color=color,
            fontsize=8.6,
            zorder=5,
            bbox={"fc": "white", "ec": "none", "pad": 0.85, "alpha": 0.98},
        )
    highlight(ax, grid, y, 1.25 if top else 0.88)
    if void:
        veto = yy[:, (16, 221)[top]]
        first, up = crossing(grid, veto, HEIGHT)
        if min(veto[:first]) <= -DEPTH:
            raise ValueError("Expected prior upper crossing")
        _, down = crossing(grid, veto, -DEPTH, first)
        ax.plot(
            grid[: np.searchsorted(grid, down) + 1],
            veto[: np.searchsorted(grid, down) + 1],
            color=ORANGE,
            ls=(0, (4, 1.7)),
            lw=1.24,
            zorder=3,
            path_effects=[pe.Stroke(linewidth=2.3, foreground="white"), pe.Normal()],
        )
        mark(ax, up, HEIGHT, "Upper hit first", (5, 8.4), ORANGE)
        mark(ax, t, barrier, "Accepted", (4.4, -8.5), BLUE)
        mark(ax, down, barrier, "Vetoed", (13.6, -9), ORANGE, marker="X")
    else:
        mark(ax, t, barrier, "First upcrossing", (4.7, 8.3))
        if top:
            k, _ = crossing(grid, y, barrier, j)
            _, second = crossing(grid, y, barrier, k)
            mark(ax, second, barrier, "Return crossing", (13, -6.6), INK, marker="D")
    ax.tick_params(labelbottom=False)


def panel(ax, letter):
    ax.text(
        0.032,
        0.94 if letter in "cd" else 0.91,
        r"$\mathbf{(" + letter + r")}$",
        ha="left",
        va="top",
        transform=ax.transAxes,
        zorder=9,
        fontsize=9,
        bbox={"fc": "white", "ec": "none", "pad": 0.6},
    )


def passage(root, void=False):
    case = "void" if void else "halo"
    fig, axes = plt.subplots(
        3, 2, sharex=True, sharey="row", figsize=(WIDTH, 5.18), height_ratios=[1.44, 1, 0.41]
    )
    fig.subplots_adjust(
        left=0.10, right=0.983, bottom=0.095, top=0.94, wspace=0.07, hspace=0.10
    )
    width = np.diff(EDGES)
    for i, run in enumerate(("sharp", "top")):
        top = i == 1
        ax, hist, delta = axes[:, i]
        heading(
            ax,
            "ab"[i],
            "Real-space top hat  (non-Markovian)" if top else r"Sharp $k$  (Markovian)",
        )
        ensemble(ax, top, void)
        data, size = read(root / "exits", run)
        draws = size * len(data)
        p = data[case + "_hits"] / size
        hist.bar(
            EDGES[:-1],
            p.mean(0) / width,
            width,
            align="edge",
            color="#a2cddd",
            ec="#538398",
            linewidth=0.25,
            label="Simulated hits",
        )
        if top:
            model = data[case + "_p"]
            hist.stairs(
                model.mean(0) / width,
                EDGES,
                baseline=None,
                color=INK,
                lw=1.02,
                label="Integrated estimate",
            )
            # Conditional and direct estimators use the same sampled histories.
            err = se(p - model)
            bias = (p - model).mean(0)
            if void:
                curve = data["lower_p"].mean(0)
            else:
                curve = predictions(np.r_[1e-6, EDGES[1:]], HEIGHT, "upcrossing")[0]
            hist.stairs(
                curve / width,
                EDGES,
                baseline=None,
                color=VIOLET if void else ORANGE,
                ls="--",
                lw=1.15,
                label="No upper veto" if void else "All upcrossings",
            )
        else:
            fine = np.linspace(0, 20, 2001)
            mid = (fine[1:] + fine[:-1]) / 2
            hist.plot(
                mid,
                exact(fine, case)[0] / np.diff(fine),
                color=INK,
                label="Two-barrier theory" if void else "First-passage theory",
            )
            if void:
                hist.plot(
                    mid,
                    exact(fine, "lower")[0] / np.diff(fine),
                    color=VIOLET,
                    ls="--",
                    lw=1.15,
                    label="No upper veto",
                )
            mass = exact(EDGES, case)[0]
            bias = p.mean(0) - mass
            err = np.sqrt(mass * (1 - mass) / draws)
        hist.set_ylim(0, 0.073 if void else 0.205)
        hist.set_yticks([0, 0.02, 0.04, 0.06] if void else [0, 0.05, 0.1, 0.15])
        hist.yaxis.set_minor_locator(AutoMinorLocator(2 if void else 5))
        hist.legend(
            loc="upper right",
            handlelength=2,
            borderaxespad=0.4,
            handletextpad=0.55,
            labelspacing=0.2,
        )
        hist.tick_params(labelbottom=False)
        # Residuals compare matched finite-bin probabilities, including the
        # sharp-k case where a continuous curve appears above.
        delta.axhspan(-2, 2, fc=PALE)
        delta.axhline(0, color=INK, lw=0.58)
        show = (err > 0) & (p.sum(0) * size >= 20)
        delta.plot(
            ((EDGES[:-1] + EDGES[1:]) / 2)[show],
            bias[show] / err[show],
            "o",
            ms=1.95,
            color=BLUE,
        )
        delta.set_ylim(-3.6, 3.6)
        delta.set_yticks([-2, 0, 2])
        delta.yaxis.set_minor_locator(AutoMinorLocator(2))
        variance(delta)
        panel(hist, "cd"[i])
        panel(delta, "ef"[i])
    axes[0, 0].set_ylabel(r"Density contrast, $\delta(S)$")
    axes[1, 0].set_ylabel(
        r"$\mathrm{d}P/\mathrm{d}S$" if void else r"$\mathrm{d}\langle N\rangle/\mathrm{d}S$"
    )
    axes[2, 0].set_ylabel(r"$\Delta p/\mathrm{SE}$")
    save(fig, root, "voids" if void else "haloes")


def repeats(root):
    fig, (ax, dist) = plt.subplots(
        2, 1, figsize=(WIDTH, 4.52), height_ratios=[1, 1.3], sharex=True
    )
    fig.subplots_adjust(left=0.1, right=0.98, top=0.93, bottom=0.106, hspace=0.26)
    heading(ax, "a", "A separated repeat on a top-hat trajectory")
    grid, yy = paths(True, 778, 4096, 500)
    y = yy[:, 98]
    ax.axhline(-DEPTH, ls="--", lw=1, color=BLUE)
    ax.axhline(0, ls=":", lw=1, color=INK)
    highlight(ax, grid, y, 1.35)
    ax.text(
        10.5,
        -DEPTH,
        r"$\delta_v=-2.81$",
        va="center",
        ha="center",
        color=BLUE,
        bbox={"fc": "white", "ec": "none", "pad": 1},
    )
    j = 0
    for wall, label, xy, color in [
        (-DEPTH, "First downcrossing", (3.9, -1.35), BLUE),
        (0, "Return to zero", (5.3, 1.15), ORANGE),
        (-DEPTH, "Second downcrossing", (13.9, -4.7), BLUE),
    ]:
        j, t = crossing(grid, y, wall, j)
        mark(ax, t, wall, label, xy, color, marker="D" if wall == 0 else "o")
    ax.set_ylabel(r"Density contrast, $\delta(S)$")
    ax.set_ylim(-6, 2)
    ax.set_yticks([-6, -4, -2, 0, 2])
    heading(dist, "b", "Completion density per unit variance")
    # The plotted points are averages over full unit bins. At small S the
    # continuous law can be half the bin average even at the bin midpoint.
    fine = np.linspace(1, 20, 1001)
    distance = 3 * DEPTH
    dist.plot(
        fine,
        distance * np.exp(-(distance**2) / (2 * fine)) / np.sqrt(2 * np.pi * fine**3),
        color=INK,
        label=r"Renewal density, $h_{3d}$",
    )
    edges = np.arange(21)
    dist.hlines(
        exact(edges, "repeat")[0],
        edges[:-1] + 0.1,
        edges[1:] - 0.1,
        color=VIOLET,
        linewidth=1.3,
        label="Brownian bin mean",
    )
    for run, col, marker, title in (
        ("sharp", ORANGE, "s", r"Sharp $k$"),
        ("top", BLUE, "o", "Top hat"),
    ):
        data, size = read(root / "exits", run)
        n = len(data) * size
        k = data["repeat_hits"].sum(0).reshape(-1, 4).sum(1)
        p = k / n
        lo, hi = wilson(k, n)
        x = np.arange(20) + 0.5
        ok = k > 0
        dist.errorbar(
            x[ok],
            p[ok],
            yerr=[p[ok] - lo[ok], hi[ok] - p[ok]],
            color=col,
            label=title,
            fmt=marker,
            ms=3.8,
            mfc="white",
            capsize=1.8,
            lw=0.9,
        )
        dist.plot(x[~ok], hi[~ok], "v", ms=4, color=col, mfc="white")
    dist.set_yscale("log")
    dist.set_ylim(7e-8, 1.55e-2)
    dist.set_ylabel(r"$f_{\rm rep}(S)$")
    dist.legend(loc="upper left", borderaxespad=0.5, handletextpad=0.5)
    dist.text(
        0.68,
        0.13,
        r"$\triangledown$  Empty bin, upper limit",
        fontsize=8.4,
        transform=dist.transAxes,
    )
    variance(dist)
    save(fig, root, "repeats")
