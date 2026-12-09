"""Plot the locked objective slices and compare the evaluated flight models."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from nested_inputs import HERE

BLUE = "#1e617a"
TEAL = "#227f71"
ORANGE = "#b95e32"
GRAY = "#65717c"
METHODS = ["J1", "J2", "J2H", "J3", "J4", "SupportPrior", "Unbounded"]
NAMES = {"J1": "Direkt R", "J0": "Direkt R", "J2": "Invers · Box", "J2H": "Invers · globale Hülle",
         "J3": "Invers · lokal + R", "J4": "R · kalibriert", "SupportPrior": "Nur lokaler Support + R",
         "Unbounded": "Invers · frei", "R_matched": "Direkt R"}
COLORS = dict(zip(METHODS, [BLUE, ORANGE, "#d29453", TEAL, "#746191", GRAY, "#9d9faa"]))


def show_landscapes(out, predictions):
    raw = json.loads((out / "objective_landscape_data.json").read_text())
    here = pd.DataFrame([{"engine": r["flight"][0], "cycle": r["flight"][1], "data": r} for r in raw])
    truth = predictions.query("method == 'J1' and budget == 8 and sensor_set == 'full14' and disturbance == 'clean'")
    truth = truth.set_index(["engine", "cycle"])
    plot = out / "objective_landscape_plots"
    plot.mkdir(exist_ok=True)
    for engines, filename in (((1, 5, 6), "zielfunktion_flow_und_abdeckung.png"),
                              ((2, 3, 4), "zielfunktion_vergleichsfaelle.png")):
        fig, axs = plt.subplots(2, 3, figsize=(13.4, 7.8), layout="constrained")
        for col, e in enumerate(engines):
            cases = here.loc[here.engine.eq(e)].sort_values("cycle").iloc[[0, -1]]
            for ax, r in zip(axs[:, col], cases.itertuples()):
                case = r.data
                y = truth.loc[(e, r.cycle), ["actual_eff", "actual_flow"]].to_numpy(dtype=float)
                a, b = np.array(case["a"]), np.array(case["b"])
                mean, scale = np.array(case["y_mean"]), np.array(case["y_scale"])
                native = lambda value: (np.array(value)*scale + mean)*100
                box = native(case["box"])
                base = np.vstack((box, y*100))
                lo, hi = base.min(axis=0), base.max(axis=0)
                axes = [np.linspace(l-.03*(h-l), h+.03*(h-l), 115) for l, h in zip(lo, hi)]
                xx, yy = np.meshgrid(*axes)
                z = (np.c_[xx.ravel(), yy.ravel()]/100 - mean)/scale
                # Excess mean-square error relative to the unconstrained minimum.
                free = np.linalg.lstsq(a, b, rcond=1e-12)[0]
                offset = z - free
                surface = (np.einsum("ni,ij,nj->n", offset, a.T@a, offset)/len(b)).reshape(xx.shape)
                positive = surface[surface > 1e-10]
                levels = np.unique(np.quantile(positive, [.002, .01, .04, .13, .33, .60, .85, 1]))
                shades = plt.colormaps["Blues"](np.linspace(.35, .85, len(levels)))
                cx = ax.contour(xx, yy, surface, levels=levels, colors=shades, linewidths=1.1)
                ax.clabel(cx, levels[::2], fontsize=6, fmt="%.2g")
                for vertices, color, ls in ((case["box"], GRAY, ":"),
                                             (case["global_hull"], BLUE, "--"),
                                             (case["local_hull"], TEAL, "-")):
                    if vertices is not None:
                        p = native([*vertices, vertices[0]])
                        ax.plot(*p.T, color=color, ls=ls, lw=1.1)
                ax.scatter(*y*100, marker="*", color="black", s=48, zorder=5)
                for name, marker, color in (("J1", "x", BLUE), ("J2", "o", ORANGE), ("J3", "^", TEAL)):
                    p = np.array(case["estimates"][name])*100
                    ax.scatter(*p, marker=marker, c=color, s=22, zorder=6)
                ax.set_title(f"Engine {e} · Zyklus {r.cycle}", fontsize=10)
                ax.set_xlim(axes[0][[0, -1]])
                ax.set_ylim(axes[1][[0, -1]])
                if col == 0:
                    ax.set_ylabel("HPC Flow (pp)")
        handles = [
            Line2D([0], [0], color=GRAY, ls=":", label="Marginale Trainingsgrenzen"),
            Line2D([0], [0], color=BLUE, ls="--", label="Globale Zielhülle"),
            Line2D([0], [0], color=TEAL, label="Lokale Schnittmenge"),
            Line2D([0], [0], marker="*", color="black", lw=0, label="Istwert"),
            Line2D([0], [0], marker="x", color=BLUE, lw=0, label="Direkt R"),
            Line2D([0], [0], marker="o", color=ORANGE, lw=0, label="J2"),
            Line2D([0], [0], marker="^", color=TEAL, lw=0, label="J3 / Fallback"),
        ]
        fig.legend(handles=handles, loc="outside lower center", ncol=4, frameon=False, fontsize=8)
        axs[-1, 1].set_xlabel("HPC Efficiency (pp)")
        fig.suptitle("Gewichtete Zielfunktion je Flug · acht Messpunkte · volle Sensorik", fontsize=13)
        fig.savefig(plot / filename, dpi=185)
        plt.close(fig)


def performance(out, scores):
    clean = scores.query("sensor_set == 'full14' and disturbance == 'clean' and subset == 'all'")
    fig, axs = plt.subplots(2, 2, figsize=(11, 6.7), layout="constrained")
    for row, n in enumerate((8, 64)):
        for ax, target, label in zip(axs[row], ("eff", "flow"), ("Efficiency", "Flow Capacity")):
            engines = np.arange(1, 7)
            methods = ["J1" if n == 8 else "J0", "J2", "J3", "J4"]
            for j, name in enumerate(methods):
                matrix = clean.query("budget == @n and method == @name and weight in ['none','shrink']")
                values = matrix.set_index("engine").loc[engines.astype(str), f"MAE_{target}"]
                ax.bar(engines + (j-1.5)*.19, values*100, width=.18,
                       color=COLORS.get(name, BLUE), label=NAMES[name])
            ax.set(xticks=engines, xlabel="Zurückgehaltene Engine", ylabel="MAE (pp)",
                   title=f"{n} Messpunkte · {label}")
            ax.grid(axis="y", alpha=.2)
    axs[0, 0].legend(frameon=False, loc="upper left", fontsize=8)
    fig.savefig(out / "vergleich_je_triebwerk.png", dpi=185)
    plt.close(fig)


def robustness(out, scores):
    subset = scores.query("budget == 8 and engine == 'macro' and subset == 'all' "
                          "and weight in ['none','shrink'] and method in ['J1','J2','J3','J4']")
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.0), layout="constrained")
    cases = [("full14", "clean"), ("full_noNc", "clean"), ("full14", "Nc_offset_0.1"), ("full14", "Nc_offset_0.5")]
    labels = ["Vollständig", "Ohne Nc", "Nc-Offset 0,1 %", "Nc-Offset 0,5 %"]
    for ax, key, title in zip(axs, ("eff", "flow"), ("HPC Efficiency", "HPC Flow Capacity")):
        for i, method in enumerate(("J1", "J2", "J3", "J4")):
            selected = subset.loc[subset.method.eq(method)]
            buckets = [selected.loc[selected.sensor_set.eq(s) & selected.disturbance.eq(d), f"MAE_{key}"].to_numpy()*100
                       for s, d in cases]
            vals = np.array([a.mean() for a in buckets])
            lo = vals - np.array([a.min() for a in buckets])
            hi = np.array([a.max() for a in buckets]) - vals
            ax.bar(np.arange(4)+(i-1.5)*.2, vals, .19, color=COLORS[method], label=NAMES[method],
                   yerr=np.maximum(0, [lo, hi]), error_kw={"linewidth": .65, "capsize": 2})
        ax.set_xticks(np.arange(4), labels, fontsize=9)
        ax.set_title(title)
        ax.set_ylabel("Makro-MAE (pp)")
        ax.grid(axis="y", alpha=.2)
    axs[1].legend(frameon=False, fontsize=8)
    fig.savefig(out / "sensorrobustheit.png", dpi=185)
    plt.close(fig)


def reconstruction(out, pred, diagnostics):
    data = pred.query("sensor_set == 'full14' and disturbance == 'clean' and budget == 8"
                      " and method == 'J2' and weight == 'shrink'")
    cols = ["engine", "cycle", "reconstructed_rms"]
    a = diagnostics.query("sensor_set == 'full14' and disturbance == 'clean' and budget == 8"
                          " and method == 'J2' and weight == 'shrink'")[cols]
    data = data.merge(a, on=["engine","cycle"], validate="one_to_one")
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    for ax, target, title in zip(axs, ("eff", "flow"), ("HPC Efficiency", "HPC Flow Capacity")):
        for group, part in data.groupby("retrospective_covered"):
            ax.scatter(part.reconstructed_rms, part[f"err_{target}"].abs()*100, s=10, alpha=.56,
                       c=TEAL if group else ORANGE, label="W und Zielpaar abgedeckt" if group else "Begrenzte Abdeckung")
        ax.set(xlabel="Gewichteter Sensor-RMS", ylabel="Absoluter Schätzfehler (pp)", title=title)
        ax.grid(alpha=.18)
    axs[0].legend(frameon=False, fontsize=8)
    fig.savefig(out/"sensorrekonstruktion_und_parameterfehler.png", dpi=185)
    plt.close(fig)


def run(out):
    scores = pd.read_csv(out / "metrics_by_engine.csv", dtype={"engine": str})
    pred = pd.read_csv(out / "predictions_by_flight.csv")
    diagnostics = pd.read_csv(out / "support_and_failure_diagnostics.csv")
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "font.size": 10})
    show_landscapes(out, pred)
    performance(out, scores)
    robustness(out, scores)
    reconstruction(out, pred, diagnostics)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE)
    run(cli.parse_args().out)
