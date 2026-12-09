"""Erzeugt Fold-Metriken, Ablationen, Feature-Nutzung und Flow-Diagnostik."""
import argparse
from itertools import combinations
import json
from pathlib import Path

import grid_b2_ds05 as grid
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

TARGETS = grid.b2.TARGETS
SHORT = ("T-Verhältnis", "T-Hub", "Nc korr.", "Druck")
FLOW = "HPC_flow_mod"
SEVERE = -0.04


def label(mask):
    return " + ".join(name for i, name in enumerate(SHORT) if mask & (1 << i)) or "A Rohsensoren"


def scores(actual, predicted):
    error = predicted - actual
    return {
        "n": len(actual), "mae": np.abs(error).mean(), "rmse": np.sqrt(np.mean(error**2)),
        "bias": error.mean(), "absolute_error_sum": np.abs(error).sum(),
        "squared_error_sum": (error**2).sum(),
    }


def fold_results(oof, config):
    metrics, ranges, focus = [], [], []
    for fold in config["baseline"]["folds"]:
        engine = fold["held_out_engine"]
        train = oof.loc[oof["engine"].isin(fold["train_engines"])]
        held = oof.loc[oof["engine"].eq(engine)]
        if (len(train), len(held)) != (fold["n_train"], fold["n_evaluated"]):
            raise ValueError(f"Ungültige Zeilenzahlen im Fold {engine}.")
        for target in TARGETS:
            col = f"actual_{target}"
            train_values = train[col].to_numpy()
            actual = held[col].to_numpy()
            low, high = train_values.min(), train_values.max()
            lower, higher = actual < low, actual > high
            within = ~(lower | higher)
            severe = actual <= SEVERE
            ranges.append({
                "engine": engine, "target": target, "train_min": low, "train_max": high,
                "held_min": actual.min(), "held_max": actual.max(), "below_n": int(lower.sum()),
                "above_n": int(higher.sum()), "within_n": int(within.sum()),
                "range_floor_mae": np.abs(actual - np.clip(actual, low, high)).mean(),
                "severe_train_rows": int((train_values <= SEVERE).sum()),
                "severe_train_engines": train.loc[train[col].le(SEVERE), "engine"].nunique(),
                "severe_train_flights": len(train.loc[train[col].le(SEVERE),
                                                       ["engine", "cycle"]].drop_duplicates()),
            })
            for mask in range(16):
                pred = held[f"m{mask:02d}_{target}"].to_numpy()
                if (not np.isfinite(pred).all()
                        or np.any((pred < low - 1e-12) | (pred > high + 1e-12))):
                    raise ValueError(f"Vorhersage außerhalb des Trainingsbereichs in {mask=}, {engine=}.")
                base = {"mask": mask, "combination": label(mask), "engine": engine, "target": target}
                metrics.append({**base, **scores(actual, pred)})
                if target == FLOW and engine in (5, 6):
                    subsets = {
                        "alle": np.ones(len(held), dtype=bool),
                        "innerhalb": within, "außerhalb": lower | higher,
                        "unterhalb": lower, "oberhalb": higher, "stark": severe,
                        "stark innerhalb": severe & within,
                        "stark außerhalb": severe & (lower | higher),
                    }
                    focus.extend({
                        **base, "subset": name,
                        "flights": held.loc[selected, "cycle"].nunique(),
                        **(scores(actual[selected], pred[selected]) if selected.any() else {"n": 0}),
                    } for name, selected in subsets.items())
    return pd.DataFrame(metrics), pd.DataFrame(ranges), pd.DataFrame(focus)


def baseline_deltas(metrics, keys):
    baseline = metrics.loc[metrics["mask"].eq(0), keys + ["mae", "rmse", "bias"]]
    out = metrics.merge(baseline, on=keys, validate="many_to_one", suffixes=("", "_A"))
    for col in ("mae", "rmse"):
        out[f"{col}_gain"] = out[f"{col}_A"] - out[col]
        out[f"{col}_gain_pct"] = 100 * out[f"{col}_gain"] / out[f"{col}_A"]
    return out


def consistency(by_engine):
    groups = {"alle 6": range(1, 7), "Engines 1–4": range(1, 5), "Engines 5–6": (5, 6)}
    tables = []
    for name, engines in groups.items():
        data = by_engine.loc[by_engine["engine"].isin(engines)]
        group = data.groupby(["mask", "combination", "target"], sort=True)
        macro = group[["mae", "rmse", "bias", "mae_A", "rmse_A"]].mean().reset_index()
        for col in ("mae", "rmse"):
            macro[f"{col}_gain"] = macro[f"{col}_A"] - macro[col]
            macro[f"{col}_gain_pct"] = 100 * macro[f"{col}_gain"] / macro[f"{col}_A"]
            pct = data[f"{col}_gain"]
            indicator = (pct > 1e-12).astype(int)
            wins = data.assign(win=indicator).groupby(
                ["mask", "combination", "target"], sort=True)["win"].sum()
            macro[f"{col}_wins"] = wins.to_numpy()
        tables.append(macro.assign(group=name, engines=len(engines)))
    return pd.concat(tables, ignore_index=True)


def factorial(by_engine):
    records = []
    for (engine, target), rows in by_engine.groupby(["engine", "target"]):
        for name in ("mae", "rmse"):
            loss = rows.set_index("mask")[name]
            for i in range(4):
                bit = 1 << i
                gains = [loss[m] - loss[m | bit] for m in range(16) if not m & bit]
                records.append({
                    "engine": engine, "target": target, "metric": name,
                    "effect": grid.FEATURES[i], "order": 1, "mean_gain": np.mean(gains),
                    "gain_when_all_others_present": loss[15 ^ bit] - loss[15],
                })
            for i, j in combinations(range(4), 2):
                a, b = 1 << i, 1 << j
                terms = [
                    loss[m | a] + loss[m | b] - loss[m] - loss[m | a | b]
                    for m in range(16) if not m & (a | b)
                ]
                records.append({
                    "engine": engine, "target": target, "metric": name,
                    "effect": f"{grid.FEATURES[i]} + {grid.FEATURES[j]}",
                    "order": 2, "mean_gain": np.mean(terms),
                })
    return pd.DataFrame(records)


def importances(out):
    mdi = pd.read_csv(out / "feature_mdi.csv")
    mdi_macro = mdi.groupby(["mask", "feature", "derived"], as_index=False)["mdi"].mean()
    derived_share = mdi.loc[mdi["mask"].isin([0, 15])].groupby(
        ["mask", "engine", "derived"], as_index=False)["mdi"].sum()
    raw = pd.read_csv(out / "feature_permutation.csv")
    per_engine = raw.groupby(["mask", "engine", "target", "group"], as_index=False).agg(
        mae_increase=("mae_increase", "mean"), rmse_increase=("rmse_increase", "mean"),
        repeat_sd_mae=("mae_increase", "std"), shuffled_rows=("shuffled_rows", "mean"),
    )
    macro = per_engine.groupby(["mask", "target", "group"], as_index=False).agg(
        mae_increase=("mae_increase", "mean"), rmse_increase=("rmse_increase", "mean"),
        engine_min_mae_increase=("mae_increase", "min"), engine_max_mae_increase=("mae_increase", "max"),
    )
    return {
        "feature_mdi_macro": mdi_macro,
        "feature_mdi_source_totals": derived_share,
        "feature_permutation_by_engine": per_engine,
        "feature_permutation_macro": macro,
    }


def make_plots(by_engine, macro, focus, importance, out):
    main = macro.loc[macro["group"].eq("alle 6")]
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 6.7), sharex=True, sharey=True,
                             layout="constrained")
    for ax, target in zip(axes, TARGETS):
        rows = main.loc[main["target"].eq(target)].sort_values("mask")
        gains = rows["mae_gain_pct"].to_numpy()
        ax.barh(range(16), gains, color=np.where(gains > 0, "#216783", "#bb6946"))
        ax.axvline(0, color="0.45", linewidth=0.8)
        ax.set(title=target, xlabel="MAE-Verbesserung gegenüber A (%)")
    axes[0].set(yticks=range(16), yticklabels=[f"{m:02d}  {label(m)}" for m in range(16)])
    axes[0].invert_yaxis()
    fig.savefig(out / "combination_comparison.png", dpi=170)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(10.6, 6.6), sharey=True, layout="constrained")
    matrix_max = by_engine["mae_gain_pct"].abs().max()
    for ax, target in zip(axes, TARGETS):
        values = by_engine.loc[by_engine["target"].eq(target)].pivot(
            index="mask", columns="engine", values="mae_gain_pct"
        ).sort_index()
        image = ax.imshow(values, cmap="RdBu", vmin=-matrix_max, vmax=matrix_max, aspect="auto")
        ax.set(title=target, xlabel="Ausgelassene Engine", xticks=range(6),
               xticklabels=grid.b2.ENGINES)
    axes[0].set(yticks=range(16), yticklabels=[f"{m:02d}  {label(m)}" for m in range(16)])
    fig.colorbar(image, ax=axes, label="MAE-Verbesserung (%)")
    fig.savefig(out / "stability_by_engine.png", dpi=170)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.3), sharey=True, layout="constrained")
    for ax, target in zip(axes, TARGETS):
        names = list(grid.BLOCKS)
        for mask, offset, tag, color in ((0, -0.16, "A Rohsensoren", "#92a8b3"),
                                         (15, 0.16, "B Alle vier", "#216783")):
            data = importance.loc[importance["target"].eq(target) & importance["mask"].eq(mask)]
            gain = data.set_index("group").loc[names, "mae_increase"]
            ax.barh(np.arange(len(names)) + offset, gain, height=0.31, label=tag, color=color)
        ax.axvline(0, color="0.4", linewidth=0.8)
        ax.set(title=target, xlabel="MAE-Anstieg nach Permutation")
    axes[0].set(yticks=range(len(names)), yticklabels=names)
    axes[0].invert_yaxis()
    axes[1].legend()
    fig.savefig(out / "grouped_permutation.png", dpi=170)
    plt.close(fig)

    best = int(main.loc[main["target"].eq(FLOW)].sort_values("mae").iloc[0]["mask"])
    masks = list(dict.fromkeys((0, 15, best)))
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3), sharey=True, layout="constrained")
    subsets = ["innerhalb", "außerhalb", "stark innerhalb", "stark außerhalb"]
    for ax, engine in zip(axes, (5, 6)):
        for k, mask in enumerate(masks):
            data = focus.loc[focus["engine"].eq(engine) & focus["mask"].eq(mask)]
            vals = data.set_index("subset").loc[subsets, "mae"]
            ax.bar(np.arange(len(subsets)) + 0.24 * (k - (len(masks) - 1) / 2), vals,
                   width=0.23, label=f"{mask:02d} {label(mask)}")
        counts = focus.loc[focus["engine"].eq(engine) & focus["mask"].eq(0)]
        for k, part in enumerate(subsets):
            if counts.loc[counts["subset"].eq(part), "n"].iat[0] == 0:
                ax.text(k, 0.001, "keine Fälle", ha="center", va="bottom", color="0.45")
        ax.set(title=f"Engine {engine}", xticks=range(len(subsets)), xticklabels=subsets)
        ax.tick_params(axis="x", labelrotation=18)
    axes[0].set_ylabel("Flow-MAE")
    handles, tags = axes[0].get_legend_handles_labels()
    fig.legend(handles, tags, loc="outside upper center", ncol=len(tags), fontsize=8)
    fig.savefig(out / "flow_error_partitions.png", dpi=170)
    plt.close(fig)


def run(out):
    config = json.loads((out / "experiment_config.json").read_text(encoding="utf-8"))
    oof = pd.read_csv(out / "predictions_oof.csv", float_precision="round_trip")
    if not oof["h5_row"].is_unique or sorted(oof["engine"].unique()) != list(grid.b2.ENGINES):
        raise ValueError("Ungültige DS05-Stichprobe.")
    metrics, ranges, focus = fold_results(oof, config)
    by_engine = baseline_deltas(metrics, ["engine", "target"])
    macro = consistency(by_engine)
    focus = baseline_deltas(focus, ["engine", "target", "subset"])
    factors = factorial(by_engine)
    factors_macro = factors.groupby(
        ["target", "metric", "order", "effect"], as_index=False
    )["mean_gain"].mean()
    usage = importances(out)
    tables = {
        "metrics_by_engine": by_engine, "stability": macro,
        "factorial_effects_by_engine": factors, "factorial_effects_macro": factors_macro,
        "flow_error_partitions": focus, "fold_target_ranges": ranges, **usage,
    }
    for name, table in tables.items():
        grid.save_csv(table, out / f"{name}.csv")
    make_plots(by_engine, macro, focus, usage["feature_permutation_macro"], out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    run(parser.parse_args().out)
