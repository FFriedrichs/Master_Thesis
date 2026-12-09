"""MAE, RMSE, Bias und Betriebspunktabdeckung für den DS05-Healthy-Pilot."""
import argparse
from pathlib import Path

import healthy_b2_ds05 as pilot
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

b2 = pilot.b2
COLORS = ("#607987", "#bb6946", "#216783", "#499678")


def scores(actual, forecast):
    error = forecast - actual
    return {"MAE": np.abs(error).mean(), "RMSE": np.sqrt(np.mean(error**2)),
            "Bias": error.mean()}


def tables(pred, diag):
    pd.testing.assert_frame_equal(pred[["h5_row", "engine", "cycle"]],
                                  diag[["h5_row", "engine", "cycle"]])
    cases = pred.merge(diag, on=["h5_row", "engine", "cycle"], validate="one_to_one")
    metrics, coverage, range_rows = [], [], []
    for engine, held in cases.groupby("engine"):
        for target in b2.TARGETS:
            actual = held[f"actual_{target}"]
            train_y = cases.loc[cases["engine"].ne(engine), f"actual_{target}"]
            lower, upper = train_y.min(), train_y.max()
            outside = ~actual.between(lower, upper)
            range_rows.append({
                "engine": engine, "target": target, "train_min": lower, "train_max": upper,
                "validation_min": actual.min(), "validation_max": actual.max(),
                "outside_n": int(outside.sum()),
                "range_floor_MAE": np.abs(actual - actual.clip(lower, upper)).mean(),
            })
            use = {
                "gesamt": np.ones(len(held), dtype=bool),
                "früh": held["early"], "spät": held["late"],
                "nah": ~held["remote"], "fern": held["remote"],
                "innerhalb_Y": ~outside, "außerhalb_Y": outside,
            }
            if target == "HPC_flow_mod":
                use.update({
                    "starker_Flow": actual <= -0.04,
                    "starker_Flow_nah": (actual <= -0.04) & ~held["remote"],
                    "starker_Flow_fern": (actual <= -0.04) & held["remote"],
                })
            for region, selected in use.items():
                rows = held.loc[selected]
                if rows.empty:
                    continue
                actual_rows = rows[f"actual_{target}"].to_numpy()
                for variant in pilot.VARIANTS:
                    forecast = rows[pilot.prediction_col(variant, target)].to_numpy()
                    if not np.isfinite(forecast).all():
                        raise ValueError(f"Fehlende Prognose für Engine {engine}.")
                    metrics.append({
                        "engine": engine, "target": target, "variant": variant,
                        "subset": region, "n": len(rows), "flights": rows["cycle"].nunique(),
                        **scores(actual_rows, forecast),
                    })
        for name, rows in (
            ("gesamt", held), ("früh", held.loc[held["early"]]),
            ("spät", held.loc[held["late"]]),
            ("starker_Flow", held.loc[held["actual_HPC_flow_mod"].le(-0.04)]),
        ):
            if rows.empty:
                continue
            coverage.append({
                "engine": engine, "subset": name, "n": len(rows),
                "flights": rows["cycle"].nunique(), "distance_threshold": rows["distance_threshold"].iat[0],
                "distance_median": rows["distance_k"].median(),
                "distance_p95": rows["distance_k"].quantile(0.95),
                "remote_pct": 100 * rows["remote"].mean(),
                "outside_any_pct": 100 * rows["outside_any"].mean(),
                **{f"outside_{w}_pct": 100 * rows[f"outside_{w}"].mean() for w in b2.W},
            })
    by_subset = pd.DataFrame(metrics)
    overall = by_subset.loc[by_subset["subset"].eq("gesamt")].copy()
    macro = overall.groupby(["target", "variant"], sort=False)[
        ["MAE", "RMSE", "Bias"]
    ].mean().reset_index()
    baseline = macro.loc[macro["variant"].eq(pilot.VARIANTS[0]), ["target", "MAE"]]
    macro = macro.merge(baseline, on="target", validate="many_to_one", suffixes=("", "_A"))
    macro["MAE_gain_pct"] = 100 * (1 - macro["MAE"] / macro["MAE_A"])
    return {
        "metrics_by_engine": overall, "metrics_macro": macro, "metrics_by_subset": by_subset,
        "healthy_operating_coverage": pd.DataFrame(coverage),
        "fold_target_ranges": pd.DataFrame(range_rows),
    }


def plots(tables, out):
    metrics = tables["metrics_by_engine"]
    fig, axes = plt.subplots(2, 1, figsize=(9, 6.4), sharex=True, layout="constrained")
    for ax, target in zip(axes, b2.TARGETS):
        for i, (variant, color) in enumerate(zip(pilot.VARIANTS, COLORS)):
            data = metrics.loc[metrics["target"].eq(target) & metrics["variant"].eq(variant)]
            ax.bar(data["engine"] + 0.19 * (i - 1.5), data["MAE"],
                   width=0.18, label=variant, color=color)
        ax.set(title=target, ylabel="MAE", xticks=b2.ENGINES)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncol=2)
    fig.supxlabel("Ausgelassene Engine")
    fig.savefig(out / "MAE_by_engine.png", dpi=170)
    plt.close(fig)

    coverage = tables["healthy_operating_coverage"]
    fig, ax = plt.subplots(figsize=(8.5, 4.6), layout="constrained")
    for offset, panel, label in ((-0.17, "früh", "Zyklen 1–10"), (0.17, "spät", "Letzte 15 %")):
        data = coverage.loc[coverage["subset"].eq(panel)]
        ax.bar(data["engine"] + offset, data["remote_pct"], width=0.32, label=label)
    ax.set(xticks=b2.ENGINES, xlabel="Ausgelassene Engine",
           ylabel="Messpunkte über der Referenzdistanz (%)")
    ax.legend()
    fig.savefig(out / "operating_coverage.png", dpi=170)
    plt.close(fig)


def run(out):
    pred = pd.read_csv(out / "predictions_oof.csv", float_precision="round_trip")
    diag = pd.read_csv(out / "coverage_rows.csv", float_precision="round_trip")
    results = tables(pred, diag)
    for name, table in results.items():
        table.to_csv(out / f"{name}.csv", index=False)
    plots(results, out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    run(parser.parse_args().out)
