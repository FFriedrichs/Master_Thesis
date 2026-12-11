"""Generate compact vector and raster figures for the Phase 5.2b report."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from run_phase52b import HERE

COLORS = {"R_noNc": "#235b79", "J2_noNc": "#707681", "Oracle_D": "#46867c", "MLP": "#ac532e"}
LABELS = {"R_noNc": "Forest ohne Nc", "J2_noNc": "J2 ohne Nc", "Oracle_D": "Oracle P30 und W25", "MLP": "MLP + Inversion"}


def main():
    plt.rcParams.update({"axes.spines.right": False, "axes.spines.top": False, "pdf.fonttype": 42,
                         "font.size": 10, "axes.grid": True, "grid.alpha": .18, "axes.axisbelow": True})
    summary = pd.read_csv(HERE/"health_metrics.csv").query("stratum=='all' and n_valid==390")
    paired = pd.read_csv(HERE/"paired_differences_by_engine.csv").query(
        "model=='MLP' and target=='flow' and against=='R_noNc'")
    fig, axes = plt.subplots(1, 3, figsize=(11.6, 3.65), layout="constrained")
    handles = []
    x = np.arange(2)
    for (model, label), offset in zip(LABELS.items(), (-.27, -.09, .09, .27)):
        for ax, target, title in zip(axes[:2], ("eff", "flow"), ("HPC Efficiency", "HPC Flow Capacity")):
            metric = summary.query("model==@model and target==@target").set_index("budget").loc[[8,64]]
            handle = ax.bar(x+offset, metric.mae_pp, width=.16, label=label, color=COLORS[model])
            ax.set(title=title, ylabel="MAE [Prozentpunkte]", xticks=x, xticklabels=["8 (S4)", "64"])
            ax.set_xlabel("Messpunkte je Flug")
        handles.append(handle)
    wide = paired.pivot(index="engine", columns="budget", values="mae_delta_pp")
    for budget, offset, color in ((8, -.16, "#bd6847"), (64, .16, "#37827f")):
        axes[2].bar(wide.index + offset, wide[budget], width=.30, color=color, label=f"{budget} Punkte")
    axes[2].axhline(0, color="#3a3f44", linewidth=.7)
    axes[2].set(title="Flow-Fehler je Triebwerk", xticks=range(1,7), xlabel="Triebwerk",
                ylabel="MAE MLP − Forest [Prozentpunkte]")
    axes[2].legend(frameon=False, loc="upper left", fontsize=8)
    fig.legend(handles, list(LABELS.values()), loc="outside upper center", ncols=4, frameon=False, fontsize=9)
    target = HERE/"figures"
    target.mkdir(exist_ok=True)
    for extension in ("png", "pdf"):
        fig.savefig(target/f"health_comparison.{extension}", dpi=240, bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    main()
