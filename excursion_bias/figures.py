"""Rebuild six publication plates from the included results."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import AutoMinorLocator, LogLocator, NullFormatter, NullLocator

from .bounds import report
from .plates import (
    BLUE,
    INK,
    ORANGE,
    PALE,
    STYLE,
    VARIANCE,
    VIOLET,
    WIDTH,
    heading,
    passage,
    repeats,
    save,
)
from .void_stats import contrast, estimates, exact, moments, read, se

MODELS = [
    ("upcrossing_", "All upcrossings", ORANGE, "--", "^"),
    ("hertz_", "Hertz", VIOLET, (0, (4, 2, 1, 2)), "s"),
    ("", "First hit", BLUE, "-", "o"),
]


def log_axis(ax, start=0.5):
    ticks = [x for x in (0.5, 1, 2, 4, 8, 16) if x >= start]
    ax.set_xscale("log")
    ax.set_xlim(start, 20)
    ax.set_xticks(ticks, [f"{x:g}" for x in ticks])
    ax.xaxis.set_minor_locator(LogLocator(base=2, subs=(1.25, 1.5, 1.75)))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(VARIANCE)


def response(ax, data, key):
    ax.axhline(0, lw=0.68, ls=":", color=INK, zorder=0)
    x = np.sqrt(data["lo"] * data["hi"])
    for prefix, name, color, ls, marker in MODELS:
        y = data[prefix + key]
        ax.plot(
            x,
            y,
            color=color,
            ms=3.5,
            marker=marker,
            ls=ls,
            lw=1.13,
            mfc="white",
            mew=0.95,
            label=name,
        )
        if not prefix:
            ax.errorbar(
                x,
                y,
                1.96 * data[key + "_se"],
                fmt="none",
                ecolor=BLUE,
                capsize=1.15,
                elinewidth=0.85,
                capthick=0.75,
                zorder=4,
            )
    log_axis(ax, data["lo"][0])
    ax.set_ylabel(r"$b_{" + key[1] + r"}^{\rm L}$")


def quadratic(root, data):
    check = report(root / "confirmation.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDTH, 2.95), width_ratios=[1.42, 1])
    fig.subplots_adjust(left=0.08, right=0.98, top=0.88, bottom=0.17, wspace=0.4)
    heading(a, "a", "Quadratic response")
    a.axvspan(1, 1.5, color=PALE, zorder=-2)
    response(a, data[1:], "b2")
    a.set_ylim(-0.7, 0.24)
    a.set_yticks([-0.6, -0.4, -0.2, 0, 0.2])
    a.legend(loc="upper right", labelspacing=0.2, handlelength=2.2, handletextpad=0.6)
    heading(b, "b", r"Selected bin, $1<S\leq 1.5$")
    b.set_xlim(-0.39, 0.22)
    b.set_ylim(-0.55, 3.6)
    b.set_xticks([-0.3, -0.2, -0.1, 0, 0.1, 0.2])
    b.axvline(0, lw=0.8, ls=":", color=INK)
    rows = [
        (name, data[prefix + "b2"][1], 0 if prefix else data["b2_se"][1], color, marker)
        for prefix, name, color, _, marker in MODELS
    ]
    rows.append(("Finer grid", check["b2"], check["b2_se"], INK, "D"))
    for j, (_, x, err, color, marker) in enumerate(rows):
        y = 3 - j
        b.errorbar(
            x,
            y,
            xerr=1.96 * err if err else None,
            fmt=marker,
            ms=2.7 if err else 4.5,
            mew=1,
            mfc="white",
            color=color,
            capsize=3,
        )
        b.text(
            x, y + 0.25, f"{x:+.3f}".replace("-", "−"), color=color, ha="center", fontsize=8.5
        )
    b.set_yticks(range(4), [r[0] for r in rows[::-1]])
    b.yaxis.set_minor_locator(NullLocator())
    b.xaxis.set_minor_locator(AutoMinorLocator(2))
    b.tick_params(axis="y", length=0)
    b.set_xlabel(r"$b_2^{\rm L}$")
    save(fig, root, "quadratic")


def precision(root, data):
    fig = plt.figure(figsize=(WIDTH, 4.95))
    gs = fig.add_gridspec(
        2,
        2,
        left=0.09,
        right=0.98,
        bottom=0.105,
        top=0.86,
        wspace=0.265,
        hspace=0.52,
        height_ratios=[1.42, 1],
    )
    for i, key in enumerate(("b1", "b2")):
        ax = fig.add_subplot(gs[0, i])
        heading(ax, "ab"[i], ["Linear response", "Quadratic response"][i])
        response(ax, data, key)
        if i == 0:
            fig.legend(
                *ax.get_legend_handles_labels(),
                ncol=3,
                loc="upper center",
                bbox_to_anchor=(0.53, 0.99),
                handlelength=2.7,
                columnspacing=2.8,
            )
    ax = fig.add_subplot(gs[1, :])
    heading(ax, "c", "Precision gain from integrating the common mode")
    for key, label, col, marker, ls in [
        ("b1", "Linear", "#267462", "D", "--"),
        ("b2", "Quadratic", INK, "P", "-"),
    ]:
        gain = data["sample_" + key + "_se"] / data[key + "_se"]
        x = np.sqrt(data["lo"] * data["hi"])
        ax.hlines(gain, data["lo"], data["hi"], colors=col, lw=1.05, linestyles=ls)
        ax.plot(x, gain, marker=marker, ms=4.3, color=col, label=label, ls="none")
    ax.set_ylabel(r"$\mathrm{SE}_{\rm sampled}/\mathrm{SE}_{\rm integrated}$")
    ax.axhline(1, color=INK, ls=":", lw=0.7)
    ax.set_ylim(0.5, 7.5)
    ax.set_yticks([1, 3, 5, 7])
    log_axis(ax)
    ax.legend(loc="upper right", ncol=2, handletextpad=0.5, columnspacing=1.2)
    save(fig, root, "precision")


def void_response(root):
    data, _ = read(root / "exits", "top")
    edges = np.r_[0, np.arange(4, 20.1, 0.5)]
    fig, axes = plt.subplots(3, 2, figsize=(WIDTH, 5.85), sharex=True, sharey="row")
    fig.subplots_adjust(
        left=0.107, right=0.981, bottom=0.085, top=0.86, wspace=0.075, hspace=0.115
    )
    configs = [
        ("lower", "No upper veto", VIOLET, ":", "s"),
        ("void", r"Collapse ($c=1.686$)", BLUE, "-", "o"),
        ("turn", r"Turnaround ($c=1.06$)", ORANGE, "--", "^"),
    ]
    for col in range(2):
        a, b, c = axes[:, col]
        heading(a, "ab"[col], "Real-space top hat" if col else r"Sharp $k$")

        def cumulative(case, top=col):
            if top:
                return moments(data, case, edges).cumsum(-1)
            return np.repeat(exact(edges, case)[:, None, :], 2, axis=1).cumsum(-1)

        lower = cumulative("lower")
        for case, label, color, ls, marker in configs:
            m = cumulative(case)
            val, inf = estimates(m)
            ref, err = contrast(m, lower)
            for j, ax in enumerate((a, b, c)):
                y = -100 * ref[0] if j == 0 else val[j]
                dy = 100 * err[0] if j == 0 else se(inf)[j]
                if not j and case == "lower":
                    continue
                ax.plot(
                    edges[1:],
                    y,
                    color=color,
                    ls=ls,
                    label=label,
                    lw=1.25,
                    marker=marker if col else None,
                    markevery=4,
                    ms=3.2,
                    mfc="white",
                )
                if col:
                    ax.fill_between(
                        edges[1:], y - 1.96 * dy, y + 1.96 * dy, color=color, alpha=0.22, lw=0
                    )
        for ax in (a, b, c):
            ax.set_xticks(range(4, 21, 4))
            ax.xaxis.set_minor_locator(AutoMinorLocator(4))
            ax.set_xlim(3.45, 20.55)
        a.axhline(0, color=INK, lw=0.68, ls=":", zorder=0)
        for letter, axis in zip(("ce", "df")[col], (b, c)):
            axis.text(
                0.89 if axis is c else 0.032,
                0.91,
                r"$\mathbf{(" + letter + r")}$",
                transform=axis.transAxes,
                va="top",
            )
        a.set_ylim(-2, 52)
        a.set_yticks(range(0, 51, 10))
        b.set_ylim(-1.21, -0.19)
        b.set_yticks([-0.2, -0.4, -0.6, -0.8, -1, -1.2])
        b.set_ylim(-1.26, -0.15)
        c.axhline(0, lw=0.75, ls=":", color=INK, zorder=0)
        c.set_ylim(-0.15, 0.85)
        c.set_yticks([-0.1, 0, 0.2, 0.4, 0.6, 0.8])
        c.yaxis.set_minor_locator(NullLocator())
        c.set_xlabel(r"Variance horizon, $T$")
    for ax, label in zip(
        axes[:, 0], ["Vetoed fraction (%)", r"$b_1^{\rm L}(\leq T)$", r"$b_2^{\rm L}(\leq T)$"]
    ):
        ax.set_ylabel(label)
    fig.legend(
        *axes[1, 1].get_legend_handles_labels(),
        loc="upper center",
        bbox_to_anchor=(0.54, 0.98),
        ncol=3,
        handlelength=2.6,
        columnspacing=2.2,
    )
    save(fig, root, "void-response")


def draw(directory="results"):
    root = Path(directory)
    with plt.rc_context(STYLE):
        data = np.genfromtxt(root / "main" / "summary.csv", names=True, delimiter=",")
        quadratic(root, data)
        precision(root, data)
        passage(root)
        passage(root, void=True)
        void_response(root)
        repeats(root)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", default="results")
    draw(parser.parse_args().directory)
