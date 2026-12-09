"""Auswertung der DS05-Feature-Varianten und der Trainingszielbereiche."""
from pathlib import Path

import json
import numpy as np
import pandas as pd

from fit_physics_b2 import FEATURES, VARIANTS, b2, prediction_col, run
import matplotlib.pyplot as plt

A, B = tuple(VARIANTS)[:2]
BINS = [-np.inf, -0.04, -0.02, -0.01, np.inf]
BANDS = ("≤ −0,04", "bis −0,02", "bis −0,01", "> −0,01")
KEY = ["variant", "target"]


def metrics(rows, keys):
    grouped = rows.groupby(keys, observed=True, sort=False)
    result = grouped.agg(
        n=("error", "size"), n_flights=("flight", "nunique"),
        MAE=("abs_error", "mean"), MSE=("squared_error", "mean"),
        Bias=("error", "mean"), absolute_error_sum=("abs_error", "sum"),
        squared_error_sum=("squared_error", "sum"),
        range_floor_MAE=("range_floor", "mean"),
    ).reset_index()
    result["RMSE"] = np.sqrt(result.pop("MSE"))
    return result


def build_tables(oof, folds):
    ranges, observations = [], []
    for fold in folds:
        engine = fold["held_out_engine"]
        train = oof["engine"].isin(fold["train_engines"])
        held = oof["engine"].eq(engine)
        for target in b2.TARGETS:
            label = f"actual_{target}"
            train_y = oof.loc[train, label]
            actual = oof.loc[held, label].to_numpy()
            lower, upper = train_y.min(), train_y.max()
            below, above = actual < lower, actual > upper
            floor = np.abs(actual - np.clip(actual, lower, upper))
            zone = np.select([below, above], ["below", "above"], default="within")
            ranges.append({
                "engine": engine, "target": target, "train_n": len(train_y),
                "validation_n": len(actual), "train_min": lower, "train_max": upper,
                "validation_min": actual.min(), "validation_max": actual.max(),
                "n_below": int(below.sum()), "n_above": int(above.sum()),
                "n_within": int((~(below | above)).sum()),
                "outside_pct": 100 * (below | above).mean(),
                "range_floor_MAE": floor.mean(),
            })
            for variant in VARIANTS:
                prediction = oof.loc[held, prediction_col(variant, target)].to_numpy()
                if (not np.isfinite(prediction).all()
                        or np.any((prediction < lower - 1e-12) | (prediction > upper + 1e-12))):
                    raise ValueError(f"Ungültige Vorhersage in {variant}, Engine {engine}.")
                error = prediction - actual
                observations.append(pd.DataFrame({
                    "variant": variant, "target": target, "engine": engine,
                    "flight": engine * 10_000 + oof.loc[held, "cycle"].to_numpy(),
                    "severity": pd.cut(actual, BINS, labels=BANDS),
                    "range_position": zone, "error": error, "abs_error": np.abs(error),
                    "squared_error": error**2, "range_floor": floor,
                }))
    rows = pd.concat(observations, ignore_index=True)
    engine_metrics = metrics(rows, KEY + ["engine"])
    baseline = engine_metrics.loc[engine_metrics["variant"].eq(A)]
    paired = engine_metrics.merge(
        baseline[["target", "engine", "MAE", "RMSE", "Bias"]],
        on=["target", "engine"], suffixes=("", "_A"), validate="many_to_one",
    )
    paired["MAE_gain"] = paired["MAE_A"] - paired["MAE"]
    paired["RMSE_gain"] = paired["RMSE_A"] - paired["RMSE"]
    macro = paired.groupby(KEY, sort=False)[
        ["MAE", "RMSE", "Bias", "MAE_A", "RMSE_A", "MAE_gain", "RMSE_gain"]
    ].mean().reset_index()
    for metric in ("MAE", "RMSE"):
        macro[f"{metric}_gain_pct"] = 100 * macro[f"{metric}_gain"] / macro[f"{metric}_A"]

    range_errors = metrics(rows, KEY + ["engine", "range_position"])
    for quantity in ("absolute", "squared"):
        col = f"{quantity}_error_sum"
        total = range_errors.groupby(KEY + ["engine"])[col].transform("sum")
        range_errors[f"{quantity}_error_share_pct"] = 100 * range_errors[col] / total
    return {
        "metrics_by_engine": paired,
        "metrics_macro": macro,
        "severity_by_engine": metrics(rows, KEY + ["engine", "severity"]),
        "severity_pooled": metrics(rows, KEY + ["severity"]),
        "fold_target_ranges": pd.DataFrame(ranges),
        "errors_by_range_position": range_errors,
        "severity_and_range_by_engine": metrics(
            rows, KEY + ["engine", "severity", "range_position"]
        ),
        "flow_engines_5_6": paired.loc[
            paired["target"].eq("HPC_flow_mod") & paired["engine"].isin([5, 6])
        ],
    }


def make_plots(tables, out):
    labels = list(VARIANTS)[1:]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharex=True, layout="constrained")
    for ax, target in zip(axes, b2.TARGETS):
        macro = tables["metrics_macro"]
        values = macro.loc[macro["target"].eq(target)].set_index("variant").loc[labels]
        gain = values["MAE_gain_pct"]
        ax.barh(labels, gain, color=np.where(gain >= 0, "#216783", "#bd6843"))
        ax.axvline(0, color="0.35", linewidth=0.8)
        ax.invert_yaxis()
        ax.set(title=target, xlabel="MAE-Verbesserung gegenüber A (%)")
    fig.savefig(out / "macro_mae_comparison.png", dpi=170)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True, layout="constrained")
    for i, engine in enumerate((5, 6)):
        data = tables["severity_by_engine"]
        data = data.loc[data["engine"].eq(engine) & data["target"].eq("HPC_flow_mod")]
        for ax, metric in zip(axes[i], ("MAE", "Bias")):
            for variant, color in ((A, "#216783"), (B, "#bd6843")):
                values = data.loc[data["variant"].eq(variant)].set_index("severity").reindex(BANDS)
                ax.plot(BANDS, values[metric], "o-", color=color, label=variant)
            ax.axhline(0, color="0.55", linewidth=0.7)
            ax.set(title=f"Engine {engine} · {metric}")
        axes[i, 0].legend()
    fig.supxlabel("Klasse des tatsächlichen HPC_flow_mod")
    fig.supylabel("Fehler in Modifikatoreinheiten")
    fig.savefig(out / "flow_engines_5_6.png", dpi=170)
    plt.close(fig)

    ranges = tables["fold_target_ranges"]
    ranges = ranges.loc[ranges["target"].eq("HPC_flow_mod")]
    fig, ax = plt.subplots(figsize=(8.5, 4.3), layout="constrained")
    for prefix, offset, color, label in (
        ("train", -0.12, "#92a8b3", "Training"), ("validation", 0.12, "#216783", "Validierung")
    ):
        ax.hlines(ranges["engine"] + offset, ranges[f"{prefix}_min"],
                  ranges[f"{prefix}_max"], color=color, linewidth=4, label=label)
    ax.set(yticks=b2.ENGINES, ylabel="Ausgelassene Engine", xlabel="HPC_flow_mod",
           title="Trainings- und Validierungsbereiche je Fold")
    ax.invert_yaxis()
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    fig.savefig(out / "flow_target_ranges.png", dpi=170)
    plt.close(fig)


def report(out):
    oof = pd.read_csv(out / "predictions_oof.csv", float_precision="round_trip")
    config = json.loads((out / "experiment_config.json").read_text(encoding="utf-8"))
    tables = build_tables(oof, config["baseline"]["folds"])
    for name, table in tables.items():
        table.to_csv(out / f"{name}.csv", index=False)
    make_plots(tables, out)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.h5, args.source, args.out)
    report(args.out)
