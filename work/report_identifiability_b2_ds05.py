"""Generate verified model comparisons and DS05 cross-target figures."""
import argparse
from pathlib import Path

import identifiability_b2_ds05 as study
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

SHORT = study.SHORT
TARGET_LABELS = {"eff": "HPC Efficiency", "flow": "HPC Flow Capacity"}
MODELS = ("A", "A_single", "R", "R_single")
COLORS = ("#0072b2", "#2a819e", "#459b72", "#5e5797", "#d55e00", "#ab405a")
FLOW_BINS = study.BAND_LABELS["flow"]
EFF_BINS = study.BAND_LABELS["eff"]


def comparison(out):
    data = study.read_csv(out / "evaluation_rows.csv")
    pred = study.read_csv(out / "single_forest_predictions_oof.csv")
    pd.testing.assert_frame_equal(data[study.KEYS], pred[study.KEYS])
    joined = data.merge(pred, on=study.KEYS, how="inner", validate="one_to_one")
    summary = pd.concat([study.error_summary(joined, m)[0] for m in MODELS], ignore_index=True)
    split = study.read_csv(out / "cross_target_errors_by_engine.csv").astype({"scope": str})
    pd.testing.assert_frame_equal(summary[summary.model.isin(study.ARCHIVE)].reset_index(drop=True),
                                  split.reset_index(drop=True), rtol=0, atol=1e-14)
    per_fold = summary.loc[summary.scope.isin(map(str, study.b2.ENGINES))]
    engine_rows = []
    for m in study.ARCHIVE:
        for engine, group in per_fold.groupby("scope"):
            scores = group.set_index("model")
            for t, short in SHORT.items():
                row = dict(features=m, engine=int(engine), target=t,
                           n_rows=int(scores.at[m, "n_rows"]), n_flights=int(scores.at[m, "n_flights"]))
                for side, model in (("joint", m), ("separate", f"{m}_single")):
                    row.update({f"{key}_{side}": scores.at[model, f"{short}_{key}"] for key in study.METRICS})
                    row.update({f"{key}_flight_{side}": scores.at[model, f"{short}_flight_{key}"]
                                for key in study.METRICS})
                engine_rows.append(row)
    by_engine = metrics_changes(pd.DataFrame(engine_rows))
    metric_cols = [f"{k}{level}_{side}" for k in study.METRICS
                   for level in ("", "_flight") for side in ("joint", "separate")]
    macro = metrics_changes(by_engine.groupby(["features", "target"])[metric_cols].mean().reset_index())
    wins = by_engine.groupby(["features", "target"]).agg(
        n_engines=("engine", "size"), engines_MAE_improved=("MAE_improvement_pct", lambda x: (x > 0).sum()),
        engines_RMSE_improved=("RMSE_improvement_pct", lambda x: (x > 0).sum())
    ).reset_index()
    macro = macro.merge(wins, on=["features", "target"], validate="one_to_one")
    _, cov = study.error_regions(joined, MODELS)
    strong = cov.loc[cov.engine.isin([5, 6]) & cov.flow_severity.ne("non_strong")]
    for name, result in {
        "separate_vs_joint_rf_by_engine": by_engine, "separate_vs_joint_rf_macro": macro,
        "separate_vs_joint_rf_error_correlations": summary, "separate_vs_joint_rf_strong_flow": strong
    }.items():
        study.write_csv(result, out / f"{name}.csv")
    return by_engine, macro


def metrics_changes(frame):
    for score in ("MAE", "RMSE"):
        for level in ("", "_flight"):
            frame[f"{score}{level}_improvement_pct"] = 100 * (
                1 - frame[f"{score}{level}_separate"] / frame[f"{score}{level}_joint"]
            )
    frame["Bias_separate_minus_joint"] = frame["Bias_separate"] - frame["Bias_joint"]
    return frame


def trajectory_plot(out):
    flights = study.read_csv(out / "target_flights.csv")
    fig = plt.figure(figsize=(12, 6), layout="constrained")
    cells = fig.add_gridspec(2, 2, width_ratios=(1.2, 1))
    space = fig.add_subplot(cells[:, 0])
    time_eff = fig.add_subplot(cells[0, 1])
    time_flow = fig.add_subplot(cells[1, 1], sharex=time_eff)
    engine_legend = []
    for engine, f in flights.groupby("engine"):
        c = COLORS[engine - 1]
        ls = "-" if engine <= 4 else "--"
        engine_legend.append(Line2D([], [], color=c, linestyle=ls, label=f"Engine {engine}"))
        for ax, x, y in ((space, "eff", "flow"), (time_eff, "life_fraction", "eff"),
                         (time_flow, "life_fraction", "flow")):
            ax.plot(f[x], f[y], color=c, ls=ls, lw=1.6)
            ax.scatter(f[x], f[y], color=c, s=12, alpha=.62, linewidth=0)
            early = f.cycle.le(10)
            ax.scatter(f.loc[early, x], f.loc[early, y], s=18, facecolors="none", edgecolors=c, linewidths=.7)
            ax.scatter(f[x].iat[-1], f[y].iat[-1], s=45, c=c, marker="D", linewidths=.6, edgecolors="white")
    space.set(title="Gemeinsamer Zielraum", xlabel="HPC Efficiency · Modifikator",
              ylabel="HPC Flow Capacity · Modifikator")
    time_eff.set(ylabel="HPC Efficiency", title="Verlauf über die beobachtete Zyklusspanne")
    time_flow.set(ylabel="HPC Flow Capacity", xlabel="Relative Zyklusposition")
    time_eff.tick_params(labelbottom=False)
    for ax in (space, time_eff, time_flow):
        ax.grid(alpha=.22, lw=.5)
    markers = [Line2D([], [], marker="o", markerfacecolor="none", color="#45515a", ls="", label="Zyklen 1–10"),
               Line2D([], [], marker="D", color="#45515a", ls="", label="Letzter Zyklus")]
    fig.legend(handles=engine_legend + markers, loc="outside lower center", ncol=4, frameon=False)
    fig.savefig(out / "target_trajectories.png", dpi=180)
    plt.close(fig)


def overlap_plot(out):
    support = study.read_csv(out / "target_overlap_summary.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.9), sharey=True, layout="constrained")
    for ax, t in zip(axes, SHORT.values()):
        rows = support.loc[support.scope.isin(map(str, study.b2.ENGINES)) & support.contrast.eq(t)]
        values = rows.pivot(index="scope", columns="mode", values="n_own_flights").astype(int)
        for i, (mode, col, label) in enumerate((
            ("unconditional", "#8dadb9", "Zielraum"), ("W", "#216996", "Ähnliche Betriebszustände"),
            ("W_phase", "#223942", "Auch ähnliche Zyklusposition")
        )):
            y = np.arange(len(values)) + (i - 1) * .23
            bars = ax.barh(y, values[mode], height=.21, color=col, label=label)
            ax.bar_label(bars, padding=3, fontsize=8)
        ax.set(xlim=(0, 72), title=f"Kontrast in {TARGET_LABELS[t]}",
               yticks=np.arange(len(values)), yticklabels=[f"Engine {i}" for i in values.index],
               xlabel="Beteiligte Flüge der jeweiligen Engine")
        ax.grid(axis="x", alpha=.2, lw=.5)
    axes[0].invert_yaxis()
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=3, frameon=False)
    fig.savefig(out / "target_overlap.png", dpi=180)
    plt.close(fig)


def error_plot(out):
    table = study.read_csv(out / "cross_target_error_cells.csv")
    vals = table[["mean_fold_scaled_bias_eff", "mean_fold_scaled_bias_flow"]].to_numpy()
    limit = np.nanmax(np.abs(vals))
    if not np.isfinite(limit) or limit == 0:
        return
    fig, axes = plt.subplots(2, 4, figsize=(15.4, 7.1), layout="constrained", sharex=True, sharey=True)
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#e6eaed")
    for i, m in enumerate(study.ARCHIVE):
        for j, (group, t) in enumerate((("1–4", "eff"), ("1–4", "flow"), ("5–6", "eff"), ("5–6", "flow"))):
            ax = axes[i, j]
            cells = table.loc[table.model.eq(m) & table.group.eq(group)].set_index(["eff_bin", "flow_bin"])
            cells = cells.reindex(pd.MultiIndex.from_product([EFF_BINS, FLOW_BINS]))
            matrix = cells[f"mean_fold_scaled_bias_{t}"].to_numpy().reshape(len(EFF_BINS), len(FLOW_BINS))
            heat = ax.imshow(matrix, norm=norm, cmap=cmap, aspect="auto")
            for (p, q), value in np.ndenumerate(matrix):
                n = int(cells["n_flights"].iat[p*len(FLOW_BINS)+q])
                annotation = f"{value:+.2f}\nn={n}" if np.isfinite(value) else f"–\nn={n}"
                ax.text(q, p, annotation.replace(".", ","), ha="center", va="center", fontsize=9,
                        color="white" if np.isfinite(value) and abs(value) > .67*limit else "#172734")
            ax.set(title=f"{m} · Engines {group}\n{TARGET_LABELS[t]}",
                   xticks=np.arange(len(FLOW_BINS)), yticks=np.arange(len(EFF_BINS)),
                   xticklabels=FLOW_BINS, yticklabels=EFF_BINS)
            ax.tick_params(axis="x", labelrotation=35)
    fig.supxlabel("Tatsächlicher Flow-Modifikator")
    fig.supylabel("Tatsächlicher Efficiency-Modifikator")
    fig.colorbar(heat, ax=axes, shrink=.77, pad=.025, label="Mittlerer Fehler / Trainings-SD")
    fig.suptitle("Signierte Fehler im Zielraum · n = Flüge · – = weniger als 5 Flüge oder 2 Engines")
    fig.savefig(out / "cross_target_errors.png", dpi=185)
    plt.close(fig)


def model_plot(by_engine, macro, out):
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.7), layout="constrained", sharex=True, sharey=True)
    for i, feature in enumerate(("R", "A")):
        for j, (target, short) in enumerate(SHORT.items()):
            ax = axes[i, j]
            t = by_engine.loc[by_engine.features.eq(feature) & by_engine.target.eq(target)].sort_values("engine")
            total = macro.loc[macro.features.eq(feature) & macro.target.eq(target)].iloc[0]
            series = list(zip(t.MAE_improvement_pct, t.RMSE_improvement_pct)) + [
                (total.MAE_improvement_pct, total.RMSE_improvement_pct)]
            positions = np.arange(len(series))
            for drift, values, label, color in zip((-.17, .17), np.array(series).T,
                                                   ("MAE", "RMSE"), ("#226a93", "#b56339")):
                ax.bar(positions + drift, values, width=.33, label=label, color=color)
            ax.axhline(0, color="#46535b", lw=.9)
            ax.axvline(5.5, color="#79868d", lw=.6, ls=":")
            ax.set(title=f"{feature} · {TARGET_LABELS[short]}",
                   xticks=positions, xticklabels=["1", "2", "3", "4", "5", "6", "Makro"])
            ax.grid(axis="y", alpha=.18)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncol=2, frameon=False)
    fig.supxlabel("Ausgelassenes Triebwerk")
    fig.supylabel("Fehlerreduktion durch getrennte Forests (%)")
    fig.savefig(out / "joint_vs_separate_rf.png", dpi=180)
    plt.close(fig)


def run(out, phase12_only):
    trajectory_plot(out)
    overlap_plot(out)
    error_plot(out)
    if not phase12_only:
        by_engine, macro = comparison(out)
        model_plot(by_engine, macro, out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--phase12-only", action="store_true")
    args = cli.parse_args()
    run(args.out, args.phase12_only)
