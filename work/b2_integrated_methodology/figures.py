"""Paired absolute errors and local geometry. Each panel keeps its own units."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

HERE = Path(__file__).resolve().parent
BLUE = "#20496b"
GREEN = "#00746b"
INK = "#142e43"
WARM = "#ae4824"
SOFT = "#dce6e9"
POINTS = ["START", "STEIG_MITTEL", "STEIG_TEILLAST"]
LABELS = ["Start", "Steigflug", "Teillast"]
plt.rcParams.update(
    {
        "text.color": INK,
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.left": False,
        "axes.spines.right": False,
        "axes.edgecolor": SOFT,
        "xtick.color": INK,
        "ytick.color": INK,
    }
)


def plot(root):
    out = root / "figures"
    out.mkdir(exist_ok=True)
    t = pd.read_csv(root / "results/cases.csv")
    g = t.query('channels == 6 and group != "clean" and method != "stress"').set_index(
        ["point", "group", "method"]
    )
    fig, axes = plt.subplots(1, 4, figsize=(12, 5.3), sharey=True)
    fig.subplots_adjust(left=0.128, right=0.973, top=0.72, bottom=0.22, wspace=0.23)
    fig.text(
        0.028, 0.905, "Gleiche Messung, andere Information zum Nc-Gain", size=18, weight="bold"
    )
    fig.text(
        0.028,
        0.835,
        "Absolute Fehler pro Störung   /   sechs Sensoren   /   Plus und Minus sind gepaarte Rauschrichtungen",
        size=11,
    )
    labels = []
    for ax, k, title, limit, ticks in zip(
        axes,
        ["err_e_pp", "err_f_pp", "D_MT", "D_MF"],
        ["Effizienz  ·  pp", "Durchsatz  ·  pp", "Temperatur  ·  K", "Schub  ·  lbf"],
        [0.12, 0.64, 0.088, 3.2],
        [[0, 0.06, 0.12], [0, 0.3, 0.6], [0, 0.04, 0.08], [0, 1.5, 3]],
        strict=True,
    ):
        ax.set_title(title, fontsize=11, weight="bold", pad=10)
        ax.set_xlim(-0.025 * limit, limit)
        ax.set_xticks(ticks)
        ax.xaxis.set_major_formatter(
            FuncFormatter(lambda value, pos: f"{value:g}".replace(".", ","))
        )
        ax.grid(axis="x", color=SOFT, linewidth=0.7)
        ax.set_axisbelow(True)
        ax.tick_params(length=0, pad=7)
        for i, p in enumerate(POINTS):
            for j, group in enumerate(("plus", "minus")):
                y = 5 - (2 * i + j)
                if ax == axes[0]:
                    labels.append(LABELS[i] + ("  +" if not j else "  −"))
                a, b = [abs(g.loc[(p, group, m), k]) for m in ["free", "cal"]]
                ax.plot([a, b], [y, y], color="#9aadb8", lw=1.6, zorder=1)
                ax.scatter(a, y, facecolor="white", edgecolor=BLUE, lw=1.6, s=72, zorder=2)
                ax.scatter(b, y, color=GREEN if b <= a else WARM, marker="D", s=30, zorder=3)
        for y in [1.5, 3.5]:
            ax.axhline(y, color=SOFT, lw=0.7)
    axes[0].set_yticks(range(5, -1, -1), labels)
    axes[0].set_ylim(-0.6, 5.6)
    fig.legend(
        handles=[
            Line2D(
                [],
                [],
                marker=m,
                markerfacecolor=face,
                markeredgecolor=col,
                markeredgewidth=1.4,
                ls="",
                label=title,
            )
            for m, face, col, title in [
                ("o", "white", BLUE, "Gain frei"),
                ("D", GREEN, GREEN, "Kalibriert, kleinerer Fehler"),
                ("D", WARM, WARM, "Kalibriert, größerer Fehler"),
            ]
        ],
        ncols=3,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.04),
        frameon=False,
    )
    fig.savefig(out / "paired.png", dpi=180)
    plt.close(fig)
    d = (
        pd.read_csv(root / "results/geometry.csv")
        .query('channels==6 and output=="MT"')
        .set_index(["point", "method"])
    )
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.7))
    fig.subplots_adjust(left=0.18, right=0.96, top=0.71, bottom=0.23, wspace=0.32)
    fig.text(0.032, 0.898, "Die schwache Richtung verläuft fast tangential", size=16, weight="bold")
    fig.text(
        0.032,
        0.815,
        "Referenz bei festem Schub   /   sechs Sensoren   /   formale Projektion mit und ohne Kalibrierung",
    )
    for ax, name, title, scale, ticks in zip(
        axs,
        ["alpha", "R_w"],
        ["Ausrichtung zur Normalen  ·  %", "Schwacher Beitrag  ·  mK"],
        [100, 1000],
        [[0, 0.5, 1, 1.5], [0, 10, 20, 30, 40]],
        strict=True,
    ):
        ax.set_title(title, size=11, weight="bold", pad=10)
        for j, (m, color) in enumerate([("free", BLUE), ("cal", GREEN)]):
            a = [d.loc[(p, m), name] * scale for p in POINTS]
            ax.barh(
                np.arange(2, -1, -1) + 0.17 - 0.34 * j,
                a,
                height=0.29,
                color=color,
                label=["Gain frei", "Kalibriert"][j],
            )
        ax.set_yticks([2, 1, 0], LABELS if ax == axs[0] else [""] * 3)
        ax.set_xticks(ticks)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, i: f"{v:g}".replace(".", ",")))
        ax.tick_params(length=0, pad=6)
        ax.grid(axis="x", color=SOFT)
        ax.set_axisbelow(True)
    fig.legend(
        *axs[0].get_legend_handles_labels(),
        loc="lower center",
        bbox_to_anchor=(0.5, 0.025),
        ncols=2,
        frameon=False,
    )
    fig.savefig(out / "geometry.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=HERE)
    plot(cli.parse_args().root)
