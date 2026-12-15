"""Static German figures, using only the verified margins and continuation data."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
INK = "#17334c"
TEAL = "#00766F"
RUST = "#B54320"
MUTED = "#506779"
PALE = "#edf1f3"
ORDER = [
    "REF",
    "REISE_M07",
    "START",
    "STEIG_MITTEL",
    "STEIG_TEILLAST",
    "STEIG_TIEF",
    "REISE_TEILLAST",
    "REISE_M07_TEIL",
    "BODEN",
]
plt.rcParams.update(
    {
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.titlecolor": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": MUTED,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "font.size": 10,
    }
)


def title(fig, main, note):
    fig.text(0.055, 0.96, main, size=17, weight="bold", va="top")
    fig.text(0.055, 0.904, note, color=MUTED, size=10, va="top")


def export(fig, out, name):
    fig.savefig(out / (name + ".png"), dpi=180, facecolor="white")
    plt.close(fig)


def number(x, digits):
    return f"{x:.{digits}f}".replace(".", ",").replace("-", "−")


def grid(table, out, metric, heading, note, filename):
    categories = {
        "slack": (TEAL, "frei"),
        "active": (INK, "aktiv"),
        "infeasible": (RUST, "Defizit"),
    }
    fig, axes = plt.subplots(3, 3, figsize=(10, 8.7))
    title(fig, heading, note)
    fig.subplots_adjust(left=0.095, right=0.98, top=0.82, bottom=0.105, hspace=0.64, wspace=0.27)
    if metric == "fuel_pct":
        colors = LinearSegmentedColormap.from_list("fuel", ["#f2f6f7", "#126a86"])
        scale = Normalize(0, table[metric].max())
    elif metric != "status":
        colors = LinearSegmentedColormap.from_list("signed", [RUST, "#f8f6f2", TEAL], N=257)
        scale = TwoSlopeNorm(0, table[metric].min(), table[metric].max())
    for name, ax in zip(ORDER, axes.flat, strict=True):
        ax.set_title(name, fontsize=10, weight="bold", pad=6)
        for row in table[table.point == name].itertuples():
            value = getattr(row, metric)
            fg = "white"
            if metric == "status":
                bg, label = categories[value]
            elif pd.isna(value):
                bg, label, fg = PALE, "–", MUTED
            else:
                if metric != "fuel_pct" and row.status == "active":
                    value = 0.0
                bg = colors(scale(value))
                label = number(value, 1 if metric == "MT_K" else 2)
                if np.dot(bg[:3], [0.2126, 0.7152, 0.0722]) > 0.57:
                    fg = INK
            ax.add_patch(plt.Rectangle((row.j - 0.5, row.i - 0.5), 1, 1, fc=bg, ec="white", lw=1.5))
            ax.text(row.j, row.i, label, ha="center", va="center", color=fg, fontsize=10)
        ax.set(xticks=range(3), yticks=range(3), xlim=(-0.5, 2.5), ylim=(2.5, -0.5))
        ax.tick_params(length=0)
        ax.spines[:].set_visible(False)
    fig.text(
        0.026,
        0.46,
        "Verlust des Effizienzfaktors [%]",
        rotation=90,
        ha="center",
        va="center",
        size=11,
    )
    fig.text(0.53, 0.035, "Verlust des Durchsatzfaktors [%]", ha="center", size=11)
    export(fig, out, filename)


def interaction(tab, out):
    fig, axs = plt.subplots(1, 3, figsize=(11, 6.3), sharey=True)
    title(
        fig,
        "Wie stark weicht der gemeinsame Effekt von der Summe ab?",
        "Je 2 % Faktorverlust  ·  Wechselwirkung = gemeinsam − einzeln (Effizienz) − einzeln (Durchsatz) + gesund",
    )
    fig.subplots_adjust(left=0.195, right=0.97, top=0.78, bottom=0.145, wspace=0.25)
    for ax, k, label in zip(
        axs,
        ["MT_K", "MF_pct", "fuel_pct"],
        [
            "Thermische Reserve\n[K]",
            "Schubreserve\n[Prozentpunkte]",
            "Mehrverbrauch\n[Prozentpunkte]",
        ],
        strict=True,
    ):
        a = (
            tab[(tab.output == k) & (tab.i == 2) & (tab.j == 2)]
            .set_index("point")
            .interaction.loc[ORDER]
        )
        lim = a.abs().max() * 1.15
        ax.set_title(label, fontsize=11, pad=11)
        ax.axvline(0, color=MUTED, lw=0.8)
        ax.set_xlim(-lim, lim)
        for n, x in enumerate(a):
            if np.isfinite(x):
                ax.plot([0, x], [n, n], color=MUTED, lw=1.3)
                ax.scatter(x, n, color=RUST if x < 0 else TEAL, zorder=3, s=37)
            else:
                ax.text(0.05 * lim, n, "entfällt", va="center", color=MUTED, size=9)
        ax.set_yticks(range(9), ORDER, fontsize=9)
        ax.set_ylim(8.5, -0.5)
        ax.grid(axis="y", color=PALE)
        ax.set_axisbelow(True)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.xaxis.set_major_locator(plt.MaxNLocator(5))
        ax.xaxis.set_major_formatter(lambda x, pos, lim=lim: number(x, 3 if lim < 0.1 else 2))
    fig.text(
        0.055,
        0.045,
        "Die Verbrauchsgröße erfordert vier zulässige Sollschubfälle. Das Vorzeichen gilt für die jeweils gezeigte Größe.",
        size=9,
        color=MUTED,
    )
    export(fig, out, "interaction")


def branches(raw, out):
    grid = pd.concat(
        [pd.read_csv(x) for x in [*raw.glob("loads_?.csv"), *raw.glob("midpoints_?.csv")]]
    )
    fig, axes = plt.subplots(2, 3, figsize=(11, 7.2))
    title(
        fig,
        "Schub entlang der berechneten Lastkurven",
        "Je Flugbedingung neun Faktorpaare  ·  Jeder Punkt ist ein Gleichgewicht  ·  Raute bei 2857 °R",
    )
    fig.subplots_adjust(left=0.09, right=0.975, top=0.79, bottom=0.185, hspace=0.48, wspace=0.26)
    for ax, name in zip(
        axes.flat, ["REF", "REISE_M07", "START", "STEIG_MITTEL", "STEIG_TIEF", "BODEN"], strict=True
    ):
        data = grid[grid.point == name]
        for (i, j), a in data.groupby(["i", "j"]):
            a = a.sort_values("cmd_R")
            c = {(0, 0): TEAL, (2, 2): RUST}.get((i, j), "#b9c9d2")
            z = 2 if i == j and i != 1 else 1
            x, y = a.FAR * 1000, a.Fn_lbf * 0.0044482216152605
            ax.plot(x, y, "o-", c=c, lw=z, ms=2.6, zorder=z)
            ax.scatter(x.iloc[-1], y.iloc[-1], color=c, s=22, marker="D", zorder=z)
        ax.set_title(name, fontsize=11, weight="bold")
        ax.grid(color=PALE)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=9)
        ax.xaxis.set_major_locator(plt.MaxNLocator(4))
        ax.yaxis.set_major_locator(plt.MaxNLocator(5))
    fig.text(0.024, 0.49, "Nettoschub [kN]", rotation=90, va="center", size=11)
    fig.text(0.53, 0.11, "Kraftstoff-Luft-Verhältnis FAR × 1000", ha="center", size=11)
    handles = [
        Line2D([], [], color=c, marker="o", ms=4, label=lab)
        for c, lab in [(TEAL, "gesund"), ("#b9c9d2", "übrige Paare"), (RUST, "je 2 % Verlust")]
    ]
    fig.legend(
        handles=handles, ncols=3, loc="lower center", frameon=False, bbox_to_anchor=(0.53, 0.014)
    )
    export(fig, out, "load_paths")


def plot(raw, results, out):
    out.mkdir(exist_ok=True, parents=True)
    t = pd.read_csv(results / "envelope.csv")
    assert len(t) == 81 and t.branch_verified.all()
    grid(
        t,
        out,
        "status",
        "Ist der gesunde Sollschub bei begrenzter T4 erreichbar?",
        "Frei = Reserve vorhanden   ·   Aktiv = am Limit   ·   Defizit = Sollschub verfehlt   ·   Modellgrenze 2857 °R",
        "envelope",
    )
    grid(
        t,
        out,
        "MT_K",
        "Thermische Reserve  [K]",
        "Temperaturlimit minus benötigte T4  ·  Negative Werte zeigen den zusätzlichen Temperaturbedarf.",
        "thermal_margin",
    )
    grid(
        t,
        out,
        "MF_pct",
        "Schubreserve  [% des Sollschubs]",
        "Verfügbarer Schub bei 2857 °R minus Sollschub, bezogen auf den gesunden Sollschub des jeweiligen Punkts.",
        "thrust_margin",
    )
    grid(
        t,
        out,
        "fuel_pct",
        "Mehrverbrauch bei gleichem Schub  [%]",
        "Bezug ist der gesunde Betrieb am selben Sollpunkt. Ein Strich kennzeichnet unerreichbaren Sollschub.",
        "fuel_penalty",
    )
    interaction(pd.read_csv(results / "finite_changes.csv"), out)
    branches(raw, out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name, folder in [("raw", "raw"), ("results", "results"), ("out", "figures")]:
        cli.add_argument("--" + name, type=Path, default=HERE / folder)
    args = cli.parse_args()
    plot(args.raw, args.results, args.out)
