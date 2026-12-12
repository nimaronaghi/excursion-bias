"""Redraw both figures from the published numeric tables, without resimulation."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator

from .bounds import report

INK, SUB, PALE = "#132d41", "#506679", "#dce5ea"
TEAL, ORANGE, PLUM = "#006c70", "#bf4b16", "#6754a1"
STYLES = [
    ("upcrossing_", "All upcrossings", ORANGE, "--", "^"),
    ("hertz_", "Hertz", PLUM, ":", "s"),
    ("", "First crossing", TEAL, "-", "o"),
]


def style(ax):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=7, labelcolor=SUB, labelsize=10.5)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=PALE, linewidth=0.9)
    ax.axhline(0, color="#8198a8", lw=1.15)


def label(fig, x, y, message, size=12, color=INK, weight="normal"):
    fig.text(x, y, message, fontsize=size, color=color, weight=weight, va="top")


def response(ax, data, key, start):
    style(ax)
    xs = np.sqrt(data["lo"] * data["hi"])[start:]
    for prefix, _, color, ls, marker in STYLES:
        y = data[prefix + key][start:]
        ax.plot(
            xs,
            y,
            color=color,
            marker=marker,
            linestyle=ls,
            lw=2.1,
            markersize=7,
            markeredgecolor="white",
            markeredgewidth=0.8,
        )
        if not prefix:
            ax.errorbar(
                xs,
                y,
                yerr=1.96 * data[key + "_se"][start:],
                fmt="none",
                color=TEAL,
                capsize=2.8,
                lw=1.5,
            )
    ax.set_xscale("log")
    ticks = [1, 2, 4, 8, 16]
    if not start:
        ticks.insert(0, 0.5)
    ax.set_xticks(ticks, labels=[str(i) for i in ticks])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlim(ticks[0], 20)
    ax.set_xlabel("Variance  S", color=SUB, labelpad=10, fontsize=11)


def draw(directory):
    directory = Path(directory)
    data = np.genfromtxt(directory / "main" / "summary.csv", names=True, delimiter=",")
    check = report(directory / "confirmation.csv")
    fig = plt.figure(figsize=(12, 5.75))
    label(
        fig,
        0.054,
        0.952,
        "The sign of the quadratic response depends on which crossings count",
        18,
        weight="bold",
    )
    label(
        fig,
        0.055,
        0.877,
        "Real-space top hat    /    P(k) ∝ k⁻²    /    Constant barrier 1.686",
        12,
        SUB,
    )
    ax = fig.add_axes([0.078, 0.198, 0.45, 0.495])
    response(ax, data, "b2", 1)
    ax.set_ylim(-0.69, 0.225)
    ax.set_yticks([-0.6, -0.4, -0.2, 0, 0.2])
    ax.set_title(
        "Quadratic Lagrangian bias", loc="left", color=INK, weight="bold", pad=18, fontsize=13
    )
    ax.axvspan(1, 1.5, color="#edf5f4", zorder=-5)
    right = fig.add_axes([0.603, 0.198, 0.355, 0.495])
    right.set_title(
        "Inside the shaded bin   ·   1 < S ≤ 1.5",
        loc="left",
        color=INK,
        weight="bold",
        pad=18,
        fontsize=13,
    )
    right.set_xlim(-0.39, 0.24)
    right.set_ylim(-0.5, 3.76)
    right.spines[:].set_visible(False)
    right.set_xticks([-0.3, -0.2, -0.1, 0, 0.1, 0.2])
    right.set_yticks([])
    right.tick_params(length=0, labelcolor=SUB, labelsize=10.5, pad=7)
    right.axvline(0, color="#8198a8", lw=1.1)
    right.set_xlabel(
        "Quadratic response  $b_2^{\\mathrm{L}}$", color=SUB, labelpad=9, fontsize=11
    )
    rows = [
        (name, data[prefix + "b2"][1], 0 if prefix else data["b2_se"][1], color, mark)
        for prefix, name, color, _, mark in STYLES
    ]
    rows.append(("Finer grid", check["b2"], check["b2_se"], INK, "D"))
    for j, (name, x, error, color, marker) in enumerate(rows):
        y = 3 - j
        right.hlines(y, -0.39, 0.24, color=PALE, lw=0.9)
        right.text(
            -0.386,
            y + 0.25,
            name,
            fontsize=11,
            weight="bold",
            color=color,
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.5},
        )
        right.text(
            0.23, y + 0.25, f"{x:+.3f}".replace("-", "−"), ha="right", color=color, fontsize=11
        )
        right.errorbar(
            x,
            y,
            xerr=1.96 * error if error else None,
            fmt=marker,
            ms=7.5,
            capsize=4,
            lw=2,
            color=color,
        )
    label(
        fig,
        0.055,
        0.059,
        "Points show bin averages. Connecting lines guide the eye. Bars show approximate 95% Monte Carlo intervals.",
        10.4,
        SUB,
    )
    fig.savefig(directory / "quadratic.png", dpi=170, facecolor="white")
    plt.close(fig)

    fig = plt.figure(figsize=(12, 7.5))
    label(
        fig, 0.056, 0.961, "First crossings across the full variance range", 19, weight="bold"
    )
    legend = [
        Line2D([], [], color=c, linestyle=ls, marker=m, label=name, lw=2)
        for _, name, c, ls, m in STYLES
    ]
    fig.legend(
        handles=legend,
        loc="upper left",
        bbox_to_anchor=(0.047, 0.91),
        ncol=3,
        frameon=False,
        fontsize=11,
        labelcolor=INK,
    )
    for i, (key, title) in enumerate([("b1", "Linear response"), ("b2", "Quadratic response")]):
        ax = fig.add_axes([0.086 + i * 0.482, 0.48, 0.388, 0.288])
        response(ax, data, key, 0)
        ax.set_title(title, loc="left", color=INK, weight="bold", fontsize=13, pad=10)
    label(
        fig,
        0.056,
        0.35,
        "Gain in precision from integrating the common mode",
        14,
        weight="bold",
    )
    ax = fig.add_axes([0.087, 0.121, 0.87, 0.16])
    style(ax)
    x = np.arange(len(data))
    for j, (key, color, title) in enumerate([("b1", SUB, "Linear"), ("b2", TEAL, "Quadratic")]):
        gain = data["sample_" + key + "_se"] / data[key + "_se"]
        ax.bar(x + (j - 0.5) * 0.38, gain, width=0.35, color=color, label=title)
    ax.set_xticks(x, labels=[f"{lo:g}–{hi:g}" for lo, hi in zip(data["lo"], data["hi"])])
    ax.set_yticks([0, 2, 4, 6])
    ax.set_ylabel("SE ratio", color=SUB)
    ax.set_xlim(-0.55, len(data) - 0.45)
    ax.legend(
        loc="lower right", bbox_to_anchor=(1, 1.02), ncol=2, frameon=False, labelcolor=INK
    )
    label(
        fig,
        0.056,
        0.047,
        "Each bar divides the sampled estimator’s standard error by the integrated estimator’s error in the same S bin.",
        10.5,
        SUB,
    )
    fig.savefig(directory / "precision.png", dpi=165, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    draw("results")
