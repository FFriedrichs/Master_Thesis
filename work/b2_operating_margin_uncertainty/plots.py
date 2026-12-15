"""Generate reproducible report figures from the reviewed scenario tables."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter

HERE = Path(__file__).resolve().parent
BLUE = "#254b70"
INK = "#142e43"
ORANGE = "#b34821"
TEAL = "#00766c"
GREY = "#566c7c"
PALE = "#e3eeee"
NAMES = {"START": "Start", "STEIG_MITTEL": "Steigflug", "STEIG_TEILLAST": "Teillast", "REF": "REF"}
BANDS = {
    "plus": "+5 °R",
    "edge": "am Limit",
    "minus": "−5 °R",
    "control": "Kontrolle",
    "knot": "Knick",
}
ORDER = [(p, l) for p in ("START", "STEIG_MITTEL") for l in ("plus", "edge", "minus")] + [
    ("STEIG_TEILLAST", "control"),
    ("REF", "knot"),
]
plt.rcParams.update(
    {
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.titlecolor": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": GREY,
        "xtick.color": GREY,
        "ytick.color": GREY,
        "font.size": 10,
    }
)


def title(fig, main, note):
    fig.text(0.05, 0.955, main, fontsize=17, fontweight="bold", va="top")
    fig.text(0.05, 0.886, note, color=GREY, fontsize=10, va="top")


def export(fig, out, name):
    fig.savefig(out / (name + ".png"), dpi=180, facecolor="white")
    plt.close(fig)


def fmt(x, nd=2):
    return f"{x:.{nd}f}".replace(".", ",").replace("-", "−")


def strip(ax, order):
    ax.set_yticks(range(len(order)), [NAMES[p] + "  ·  " + BANDS[l] for p, l in order])
    ax.set_ylim(len(order) - 0.5, -0.5)
    ax.spines["left"].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=PALE)
    ax.tick_params(axis="y", length=0, pad=7)


def residuals(res, out):
    h = pd.read_csv(res / "h1.csv").set_index(["point", "label", "output"])
    fig, axes = plt.subplots(1, 3, figsize=(11, 6), sharey=True)
    title(
        fig,
        "Wie stark sinkt der Restfehler bei halbiertem Radius?",
        "Median |Rest groß| / |Rest klein|  ·  Schattierung zeigt den Prüfbereich von 3 bis 5  ·  Zahl in Klammern gibt gültige Paare an",
    )
    fig.subplots_adjust(left=0.215, right=0.968, top=0.75, bottom=0.15, wspace=0.16)
    for ax, k, label in zip(
        axes,
        ["MT", "MF", "q"],
        ["Temperaturreserve", "Schubreserve", "Brennstoffstrom"],
        strict=True,
    ):
        strip(ax, ORDER[:-1])
        ax.set_title(label, fontweight="bold", size=11, pad=10)
        ax.axvspan(3, 5, color="#d8ede8", zorder=-1)
        ax.axvline(4, lw=0.8, c=TEAL)
        ax.set_xticks([2, 3, 4, 5, 6])
        ax.set_xlim(1.7, 6.6)
        for i, key in enumerate(ORDER[:-1]):
            z = h.loc[(*key, k)]
            if np.isfinite(z["median"]):
                ax.scatter(
                    z["median"],
                    i,
                    s=40,
                    color=TEAL if z.result == "supported" else ORANGE,
                    zorder=3,
                )
                ax.text(4.3, i, f"{fmt(z['median'])} ({z.valid})", size=9, va="center")
            else:
                ax.text(
                    4.3,
                    i,
                    "entfällt" if z.result == "not_applicable" else "offen",
                    size=9,
                    va="center",
                    color=GREY,
                )
    fig.text(
        0.05,
        0.043,
        "Nur Paare in unveränderter Kennfeldzelle oberhalb der Wiederholungsgrenze. Bei wahrem Defizit entfällt der Verbrauch.",
        color=GREY,
        size=9,
    )
    export(fig, out, "linearization_residuals")


def correlation(res, out):
    data = pd.read_csv(res / "ensemble_moments.csv")
    d = data[
        (data.domain == "margins")
        & (data.bias == "zero")
        & (data["first"] == data.second)
        & (data.label == "edge")
    ]
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.3))
    title(
        fig,
        "Korrelation und Streuung am aktiven Limit",
        "Standardabweichung der Reservefehler bei Bias null  ·  exakte Gewichte ¼  ·  synthetische Faktoren",
    )
    fig.subplots_adjust(top=0.785, bottom=0.17, left=0.115, right=0.965, wspace=0.27, hspace=0.52)
    for row, p in enumerate(["START", "STEIG_MITTEL"]):
        for j, k in enumerate(["MT", "MF"]):
            ax = axes[row, j]
            g = d[(d.point == p) & (d["first"] == k)]
            ax.set_title(
                NAMES[p] + "  ·  " + ("Temperatur [K]" if j == 0 else "Schub [lbf]"),
                size=11,
                fontweight="bold",
            )
            for n, (s, a) in enumerate(g.groupby("s")):
                x = np.arange(3) + 0.19 * (2 * n - 1)
                a = a.sort_values("rho")
                ax.bar(x, a.direct_sd, width=0.34, color=[TEAL, BLUE][n])
                ax.scatter(
                    x, a.linear_sd, facecolor="white", edgecolor=INK, marker="D", s=30, zorder=4
                )
            ax.set_xticks(range(3), ["ρ = −0,8", "ρ = 0", "ρ = +0,8"])
            ax.set_ylim(0, 1.12 * g.direct_sd.max())
            ax.set_axisbelow(True)
            ax.grid(axis="y", color=PALE)
            ax.yaxis.set_major_formatter(FuncFormatter(lambda x, pos: fmt(x, 1 if x < 5 else 0)))
    fig.legend(
        handles=[
            Patch(color=TEAL, label="direkt · s = 0,0005"),
            Patch(color=BLUE, label="direkt · s = 0,002"),
            Line2D(
                [],
                [],
                color=INK,
                marker="D",
                markerfacecolor="white",
                ls="",
                label="linear · jeweilige Skala",
            ),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.04),
        ncols=3,
        frameon=False,
    )
    export(fig, out, "correlation")


def directions(res, out):
    d = pd.read_csv(res / "h3.csv")
    fig, axs = plt.subplots(1, 2, figsize=(11, 5.9), sharey=True)
    title(
        fig,
        "Gleicher Faktorfehler, unterschiedliche Folgen",
        "Maximum tangential / Maximum normal in Prozent  ·  direkte Beträge beider Vorzeichen  ·  logarithmische Achse",
    )
    fig.subplots_adjust(top=0.75, bottom=0.258, left=0.105, right=0.965, wspace=0.15)
    for ax, k, title_text in zip(
        axs, ["MT", "MF"], ["Temperaturreserve", "Schubreserve"], strict=True
    ):
        ax.set_title(title_text, size=11, weight="bold")
        ax.set_yscale("log")
        ax.axhline(10, ls="--", color=ORANGE)
        ax.text(3, 13, "10 %", ha="right", color=ORANGE, size=9)
        ax.axvspan(0.79, 1.21, color=PALE)
        for i, (p, c) in enumerate([("START", TEAL), ("STEIG_MITTEL", BLUE)]):
            part = d[(d.point == p) & (d.output == k)].sort_values("radius")
            for j, r in enumerate(part.itertuples()):
                ax.scatter(
                    j + (i - 0.5) * 0.24,
                    100 * r.ratio,
                    s=57,
                    marker=["o", "s"][i],
                    ec=c,
                    lw=1.6,
                    fc="white" if r.with_classification == "inconclusive" else c,
                    zorder=3,
                )
        ax.set_xticks(range(4), ["0,00025", "0,0005", "0,001", "0,002"])
        ax.set_xlim(-0.35, 3.35)
        ax.set_ylim(0.0001, 35)
        ax.set_yticks(
            [0.0001, 0.001, 0.01, 0.1, 1, 10], ["0,0001", "0,001", "0,01", "0,1", "1", "10"]
        )
        ax.set_xlabel("Radius im Faktorraum", labelpad=7)
        ax.grid(axis="y", color=PALE)
        ax.set_axisbelow(True)
    fig.legend(
        handles=[
            Line2D([], [], marker=m, ls="", color=c, label=l)
            for m, c, l in [("o", TEAL, "Start"), ("s", BLUE, "Steigflug")]
        ],
        ncols=2,
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.077),
    )
    fig.text(
        0.05,
        0.04,
        "Hohle Symbole kennzeichnen offene Klassifikationen oder Zellwechsel. Der schattierte Bereich markiert den Hauptradius.",
        size=9,
        color=GREY,
    )
    export(fig, out, "directions")


def decisions(res, out):
    d = pd.read_csv(res / "confusion.csv")
    d = d[d.group == "center"].set_index(["point", "label", "comparison"])
    fig, axs = plt.subplots(1, 2, figsize=(11, 6.6), sharey=True)
    title(
        fig,
        "Welche Entscheidung ändert sich?",
        "Fallzahlen je Zentrum  ·  152 Störungen je regulärem Bezug  ·  16 einseitige Vergleiche bei REF",
    )
    fig.subplots_adjust(left=0.21, right=0.95, top=0.75, bottom=0.16, wspace=0.14)
    for ax, k, name in zip(
        axs, ["AB", "BC"], ["Diagnosefehler  ·  A → B", "Linearisierung  ·  B → C"], strict=True
    ):
        strip(ax, ORDER)
        ax.set_title(name, weight="bold", size=11, pad=14)
        xmax = max(d.loc[(*key, k)][["FA", "FR", "open"]].sum() for key in ORDER)
        for i, key in enumerate(ORDER):
            row = d.loc[(*key, k)]
            start = 0
            for col, c in zip(["FA", "FR", "open"], [ORANGE, BLUE, "#9baab1"], strict=True):
                x = row[col]
                ax.barh(i, x, left=start, color=c, height=0.46)
                start += x
            ax.text(
                xmax * 1.14 + 0.15,
                i,
                f"{int(row.FA)} / {int(row.FR)} / {int(row.open)}",
                size=9,
                va="center",
            )
        ax.set_xlim(0, max(1, xmax) * 1.58 + 0.3)
        ax.xaxis.set_major_locator(plt.MaxNLocator(5, integer=True))
        ax.spines["bottom"].set_visible(False)
        ax.set_xticks([])
    fig.legend(
        handles=[
            Patch(color=c, label=l)
            for c, l in [
                (ORANGE, "falsche Freigabe"),
                (BLUE, "falsche Ablehnung"),
                ("#9baab1", "offen"),
            ]
        ],
        loc="lower center",
        ncols=3,
        frameon=False,
        bbox_to_anchor=(0.5, 0.071),
    )
    fig.text(
        0.05,
        0.043,
        "Zahlen in Legendenreihenfolge. Die Balken sind je Vergleich separat skaliert. Offene Fälle zählen im Nenner.",
        size=9,
        color=GREY,
    )
    export(fig, out, "decisions")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--results", type=Path, default=HERE / "results")
    cli.add_argument("--out", type=Path, default=HERE / "figures")
    a = cli.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    for f in (residuals, correlation, directions, decisions):
        f(a.results, a.out)
