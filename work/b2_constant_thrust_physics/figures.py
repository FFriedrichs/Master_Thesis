"""Plot the paired model results. All percentages use the healthy T4 reference."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MaxNLocator

HERE = Path(__file__).resolve().parent
BLUE = "#195781"
RED = "#b54223"
INK = "#142f44"
GREY = "#566c7b"
LABELS = {
    "BODEN": "Boden",
    "START": "Start",
    "STEIG_TIEF": "Steigflug · tief",
    "STEIG_MITTEL": "Steigflug · mittel",
    "STEIG_TEILLAST": "Steigflug · Teillast",
    "REISE_M07": "Reise · M 0,7",
    "REISE_M07_TEIL": "M 0,7 · Teillast",
    "REISE_TEILLAST": "M 0,8 · Teillast",
    "REF": "REF · M 0,8",
}
PLOTS = [
    ("Wf_lbm_s", "Brennstoffmassenstrom", "fuel"),
    ("TSFC_lbm_h_lbf", "Schubspezifischer Verbrauch", "tsfc"),
    ("T4_degR", "Brennkammeraustrittstemperatur", "T4"),
    ("HPC_shaft_power_hp", "Leistungsbedarf des HPC", "HPC"),
    ("HPT_power_hp", "Leistungsabgabe der HPT", "HPT"),
    ("Nc_rpm", "Mechanische Kerndrehzahl", "Nc"),
    ("Fn_lbf", "Nettoschub", "thrust"),
]


def plot(results, out):
    out.mkdir(exist_ok=True, parents=True)
    table = pd.read_csv(results / "comparison.csv")
    limits = pd.read_csv(results / "operating_points.csv")
    pts = [p for p in LABELS if p in set(table.point)]
    y = np.arange(len(pts))
    for k, title, file in PLOTS:
        df = table[table.output == k].copy()
        temp = k == "T4_degR"
        df["value"] = df.delta_native / 1.8 if temp else df.change_pct
        span = np.ptp(np.r_[0, df.value])
        fig, axs = plt.subplots(1, 3, figsize=(11.6, 5.9), sharex=True, sharey=True)
        fig.subplots_adjust(left=0.18, right=0.976, top=0.75, bottom=0.18, wspace=0.10)
        fig.text(
            0.028,
            0.929,
            "PHYSICS & ENERGY     /     PHASE 6.1     /     HBTF",
            fontsize=9,
            color=GREY,
            weight="bold",
        )
        fig.text(0.028, 0.847, title, fontsize=19, weight="bold", color=INK)
        fig.legend(
            handles=[
                Line2D([], [], ls="", color=c, marker=m, label=l, ms=7)
                for c, m, l in [(BLUE, "o", "T4 konstant"), (RED, "D", "Nettoschub konstant")]
            ],
            loc="upper right",
            bbox_to_anchor=(0.98, 0.96),
            ncol=2,
            frameon=False,
            labelcolor=INK,
        )
        for ax, case, subtitle in zip(
            axs,
            ["eff", "flow", "both"],
            ["Effizienzfaktor −1 %", "Kapazitätsfaktor −1 %", "Beide Faktoren −1 %"],
            strict=True,
        ):
            d = df[df.case == case].pivot(index="point", columns="mode", values="value").loc[pts]
            ax.set_title(subtitle, fontsize=11, color=INK, pad=12, weight="bold")
            ax.axvline(0, color="#96a9b5", lw=1, zorder=1)
            ax.grid(axis="x", color="#e2e9ed", lw=0.8, zorder=0)
            for i, p in enumerate(pts):
                ax.plot(
                    d.loc[p, ["T4", "Fn"]], [i + 0.08, i - 0.08], color="#a5b7c1", lw=1.5, zorder=2
                )
            ax.scatter(
                d["T4"],
                y + 0.08,
                s=40,
                marker="o",
                color=BLUE,
                edgecolors="white",
                lw=0.6,
                zorder=4,
            )
            ax.scatter(
                d["Fn"], y - 0.08, s=35, marker="D", color=RED, edgecolors="white", lw=0.6, zorder=5
            )
            if temp:
                high = limits[
                    (limits["mode"] == "Fn") & (limits.case == case) & limits.above_2857
                ].point
                ix = [i for i, p in enumerate(pts) if p in set(high)]
                ax.scatter(
                    d["Fn"].iloc[ix],
                    y[ix] - 0.08,
                    s=92,
                    marker="D",
                    facecolors="none",
                    edgecolors=RED,
                    lw=0.9,
                    zorder=6,
                )
            ax.set_yticks(y, [LABELS[p] for p in pts])
            ax.set_ylim(len(y) - 0.45, -0.55)
            ax.set_xlim(min(0, df.value.min()) - 0.08 * span, max(0, df.value.max()) + 0.08 * span)
            ax.xaxis.set_major_locator(MaxNLocator(5))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:g}".replace(".", ",")))
            ax.tick_params(length=0, pad=6, colors=GREY, labelsize=9)
            ax.spines[:].set_visible(False)
        unit = "Kelvin" if temp else "Prozent"
        fig.text(
            0.028,
            0.061,
            "Änderung in " + unit + " gegenüber dem gesunden Zustand am jeweiligen Flugpunkt.",
            color=INK,
            fontsize=10,
        )
        if temp:
            fig.text(
                0.028,
                0.023,
                "Umrandete Rauten überschreiten 2857 °R. Die Markierung bezeichnet die historische Referenztemperatur.",
                color=GREY,
                fontsize=9,
            )
        fig.savefig(out / (file + ".png"), dpi=180)
        plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--results", type=Path, default=HERE / "results")
    cli.add_argument("--out", type=Path, default=HERE / "figures")
    args = cli.parse_args()
    plot(args.results, args.out)
