"""Ergänzt die DS05-Baseline aus gespeicherten Development-OOF-Prognosen.

Bias = Vorhersage minus Istwert. Alle Fehler stehen in den Originaleinheiten.
Die Degradationsklassen sind feste deskriptive Grenzen in den Istwerten.
Die Gesamtauswertung pro Klasse gewichtet die darin enthaltenen Zeilen gleich.
"""

import json
from pathlib import Path

import train_b2_ds05 as b2
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BINS = [-np.inf, -0.04, -0.02, -0.01, np.inf]
BANDS = ("≤ −0,04", "−0,04 bis −0,02", "−0,02 bis −0,01", "> −0,01")
MODELS = ("RF", "Median")
METRICS = ("MAE", "RMSE", "Bias")


def scores(rows):
    result = {
        "n": len(rows),
        "n_engine_cycles": len(rows[["engine", "cycle"]].drop_duplicates()),
    }
    for model in MODELS:
        errors = rows[model] - rows["actual"]
        result.update({
            f"{model}_MAE": errors.abs().mean(),
            f"{model}_RMSE": np.sqrt(errors.pow(2).mean()),
            f"{model}_Bias": errors.mean(),
        })
    return result


def verify_inputs(h5, source, pred, config):
    expected = {
        "split": "dev", "splitter": "LeaveOneGroupOut",
        "model": "RandomForestRegressor",
        "features": [*b2.W, *b2.SENSORS], "targets": list(b2.TARGETS),
        "target_zero_based_columns": [4, 5],
    }
    if any(config.get(key) != value for key, value in expected.items()):
        raise ValueError("Die Konfiguration passt nicht zur DS05-Development-Baseline.")
    if any(config["model_params"].get(key) != value for key, value in b2.FOREST.items()):
        raise ValueError("Die gespeicherten Forest-Parameter passen nicht zum Quellskript.")
    if config["dataset_bytes"] != h5.stat().st_size:
        raise ValueError("Die HDF5-Dateigröße weicht vom aufgezeichneten Datensatz ab.")

    _, targets, ids, strata = b2.load_sample(h5)
    pd.testing.assert_frame_equal(pred[ids.columns], ids, check_dtype=False)
    pd.testing.assert_frame_equal(pd.read_csv(source / "sampling_cycles.csv"),
                                  strata, check_dtype=False)
    actual = [f"actual_{name}" for name in b2.TARGETS]
    np.testing.assert_array_equal(pred[actual].to_numpy(), targets)
    if not np.isfinite(pred[[f"pred_{name}" for name in b2.TARGETS]].to_numpy()).all():
        raise ValueError("Mindestens eine Out-of-Fold-Vorhersage fehlt.")

    units = ids["engine"].to_numpy()
    folds = []
    for train, held in b2.LeaveOneGroupOut().split(ids, groups=units):
        engine = int(units[held][0])
        folds.append({
            "held_out_engine": engine, "train_engines": np.unique(units[train]).tolist(),
            "n_train": len(train), "n_evaluated": len(held),
        })
    if folds != config["folds"]:
        raise ValueError("Die rekonstruierten Engine-Folds weichen vom Protokoll ab.")
    return folds


def plot_severity(severity, out):
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.8), sharex=True, layout="constrained")
    for i, target in enumerate(b2.TARGETS):
        group = severity.loc[severity["target"].eq(target)].set_index("severity").reindex(BANDS)
        for ax, metric in zip(axes[i], ("MAE", "Bias")):
            for model, color in zip(MODELS, ("#216783", "#b06a2d")):
                ax.plot(range(len(BANDS)), group[f"{model}_{metric}"],
                        marker="o", color=color, label=model)
            if metric == "Bias":
                ax.axhline(0, color="0.55", linewidth=0.9)
            ax.set(title=f"{target} · {metric}", xticks=range(len(BANDS)),
                   xticklabels=BANDS)
        axes[i, 0].legend()
    fig.supxlabel("Klasse des tatsächlichen Modifikators")
    fig.supylabel("Fehler in Modifikatoreinheiten")
    fig.savefig(out / "error_by_severity.png", dpi=170)
    plt.close(fig)


def run(h5, source, out):
    config = json.loads((source / "config.json").read_text(encoding="utf-8"))
    pred = pd.read_csv(source / "predictions_oof.csv", float_precision="round_trip")
    folds = verify_inputs(h5, source, pred, config)
    metrics, by_engine, pooled = [], [], []

    for target in b2.TARGETS:
        actual, forecast = f"actual_{target}", f"pred_{target}"
        rows = pred[["engine", "cycle", actual, forecast]].rename(
            columns={actual: "actual", forecast: "RF"}
        )
        rows["Median"] = np.nan
        rows["severity"] = pd.cut(rows["actual"], BINS, labels=BANDS)
        for fold in folds:
            engine = fold["held_out_engine"]
            held = rows["engine"].eq(engine)
            train = rows["engine"].isin(fold["train_engines"])
            median = rows.loc[train, "actual"].median()
            rows.loc[held, "Median"] = median
            subset = rows.loc[held]
            metrics.append({
                "engine": engine, "target": target, "train_median": median, **scores(subset),
            })
            for band, values in subset.groupby("severity", observed=True):
                by_engine.append({
                    "engine": engine, "target": target, "severity": band, **scores(values),
                })
        for band, values in rows.groupby("severity", observed=True):
            pooled.append({"target": target, "severity": band, **scores(values)})
        pred[f"pred_median_{target}"] = rows["Median"]

    metrics = pd.DataFrame(metrics).sort_values(["engine", "target"])
    severity = pd.DataFrame(pooled)
    columns = [f"{model}_{metric}" for model in MODELS for metric in METRICS]
    macro = metrics.groupby("target", sort=False)[columns].mean().reset_index()

    out.mkdir(parents=True, exist_ok=True)
    for name, table in (
        ("metrics_by_engine", metrics),
        ("metrics_macro", macro),
        ("severity_by_engine", pd.DataFrame(by_engine)),
        ("severity_pooled", severity),
        ("predictions_with_median", pred),
    ):
        table.to_csv(out / f"{name}.csv", index=False)

    b2.plot_predictions(pred, metrics.rename(columns={"RF_MAE": "MAE"}), out)
    plot_severity(severity, out)
    evaluation = {
        "baseline": "Zielmedian separat aus den fünf Trainings-Engines je Fold",
        "bias": "Vorhersage minus tatsächlicher Wert",
        "macro": "arithmetisches Mittel der sechs Engine-Metriken",
        "severity_cutpoints": [-0.04, -0.02, -0.01],
        "severity_right_closed": True,
        "verified_folds": folds,
        "training_configuration": config,
    }
    (out / "evaluation_config.json").write_text(
        json.dumps(evaluation, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(metrics.to_string(index=False))
    print(f"Ergebnisse gespeichert in {out}")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5", required=True, type=Path)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    run(args.h5, args.source, args.out)
