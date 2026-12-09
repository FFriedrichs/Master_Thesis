"""B2-Referenzmodell auf DS05: Random Forest mit sechs Development-Folds.

Je Triebwerk dieselbe Anzahl gleichmäßig über den Zyklusrang verteilter
Flugzyklen, einschließlich erstem und letztem Zyklus. Die Anzahl entspricht
der kleinsten Zykluszahl der sechs Engines. Pro ausgewähltem Flug werden
64 Positionen aus der Mitte gleich breiter Abschnitte der HDF5-Zeilenfolge
verwendet. Falls ein Flug weniger Zeilen enthält, gilt das kleinere Budget
für alle ausgewählten Flüge. Diese Auswahl verwendet nur unit und cycle.

Jeder Fold trainiert auf fünf Engines. Beide Zielspalten werden anhand der
Trainingsdaten standardisiert, gemeinsam vorhergesagt und vor Bewertung
zurücktransformiert. So dominiert im Baum-Split nicht automatisch die
Zielgröße mit der größeren Trainingsvarianz. MAE/RMSE sind in den
Originaleinheiten. Die Auswertung gilt für die ausgewählte Dev-Stichprobe.
"""

import argparse
import json
import sys
from pathlib import Path

import h5py
import matplotlib
import numpy as np
import pandas as pd
import sklearn
from sklearn.compose import TransformedTargetRegressor
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.preprocessing import StandardScaler

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ENGINES = (1, 2, 3, 4, 5, 6)
ROWS_PER_CYCLE = 64
W = ("alt", "Mach", "TRA", "T2")
SENSORS = ("T24", "T30", "T48", "T50", "P15", "P2", "P21", "P24",
           "Ps30", "P40", "P50", "Nf", "Nc", "Wf")
TARGETS = ("HPC_eff_mod", "HPC_flow_mod")
FOREST = dict(n_estimators=100, max_depth=14, min_samples_leaf=8,
              max_features=1.0, bootstrap=True, random_state=42)


def select_rows(unit_cycle):
    units = tuple(np.unique(unit_cycle[:, 0]))
    if units != ENGINES or not np.isfinite(unit_cycle).all():
        raise ValueError("A_dev muss die sechs Engines und endliche Zyklen enthalten.")

    groups = {}
    for engine in ENGINES:
        rows = np.flatnonzero(unit_cycle[:, 0] == engine)
        cycle = unit_cycle[rows, 1]
        ordered = np.argsort(cycle, kind="stable")
        cycles, starts = np.unique(cycle[ordered], return_index=True)
        groups[engine] = list(zip(cycles, np.split(rows[ordered], starts[1:])))

    n_cycles = min(map(len, groups.values()))
    chosen = []
    for engine, flights in groups.items():
        positions = np.rint(np.linspace(0, len(flights) - 1, n_cycles)).astype(int)
        chosen.extend((engine, *flights[i]) for i in positions)

    budget = min(ROWS_PER_CYCLE, min(len(rows) for _, _, rows in chosen))
    strata = pd.DataFrame([
        {"engine": engine, "cycle": int(cycle), "available_rows": len(rows),
         "selected_rows": budget}
        for engine, cycle, rows in chosen
    ])
    rows = np.concatenate([
        flight_rows[((2 * np.arange(budget) + 1) * len(flight_rows)) // (2 * budget)]
        for _, _, flight_rows in chosen
    ])
    return np.sort(rows), strata


def read_rows(dataset, rows, columns):
    return np.concatenate([
        dataset[rows[start:start + 1024], columns]
        for start in range(0, len(rows), 1024)
    ])


def load_sample(path):
    with h5py.File(path, "r") as h5:
        for block, columns, expected in (
            ("A", slice(0, 2), ("unit", "cycle")),
            ("W", slice(None), W),
            ("X_s", slice(None), SENSORS),
            ("T", slice(4, 6), TARGETS),
        ):
            names = tuple(name.strip() for name in h5[f"{block}_var"].asstr()[:])
            if names[columns] != expected:
                raise ValueError(f"Unerwartete Spalten in {block}_var.")

        unit_cycle = h5["A_dev"][:, :2]
        rows, strata = select_rows(unit_cycle)
        x = np.hstack([read_rows(h5[name], rows, slice(None))
                       for name in ("W_dev", "X_s_dev")])
        y = read_rows(h5["T_dev"], rows, slice(4, 6))

    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("Die Stichprobe enthält ungültige Merkmale oder Zielwerte.")
    data = pd.DataFrame(unit_cycle[rows], columns=["engine", "cycle"], dtype=int)
    data.insert(0, "h5_row", rows)
    return x, y, data, strata


def evaluate(x, y, predictions, jobs):
    groups = predictions["engine"].to_numpy()
    oof = np.full(y.shape, np.nan)
    metrics, folds = [], []
    for train, held in LeaveOneGroupOut().split(x, groups=groups):
        engine = int(groups[held][0])
        model = TransformedTargetRegressor(
            regressor=RandomForestRegressor(**FOREST, n_jobs=jobs),
            transformer=StandardScaler(),
        )
        model.fit(x[train], y[train])
        oof[held] = model.predict(x[held])
        error = oof[held] - y[held]
        folds.append({
            "held_out_engine": engine, "train_engines": np.unique(groups[train]).tolist(),
            "n_train": len(train), "n_evaluated": len(held),
        })
        for j, target in enumerate(TARGETS):
            lower, upper = y[train, j].min(), y[train, j].max()
            actual = y[held, j]
            metrics.append({
                "engine": engine, "target": target, "n": len(held),
                "MAE": np.abs(error[:, j]).mean(),
                "RMSE": np.sqrt(np.mean(error[:, j] ** 2)),
                "bias_pred_minus_actual": error[:, j].mean(),
                "train_target_min": lower, "train_target_max": upper,
                "held_target_min": actual.min(), "held_target_max": actual.max(),
                "held_outside_train_range_pct": 100 * ((actual < lower) | (actual > upper)).mean(),
            })
        print(f"Engine {engine} bewertet ({len(train)} Training, {len(held)} Evaluation).", flush=True)
    for j, target in enumerate(TARGETS):
        predictions[f"actual_{target}"] = y[:, j]
        predictions[f"pred_{target}"] = oof[:, j]
    return pd.DataFrame(metrics), folds


def plot_predictions(predictions, metrics, out):
    for target in TARGETS:
        actual, predicted = f"actual_{target}", f"pred_{target}"
        both = predictions[[actual, predicted]].to_numpy()
        lo, hi = float(both.min()), float(both.max())
        pad = max((hi - lo) * 0.035, 1e-6)
        limits = (lo - pad, hi + pad)
        fig, axes = plt.subplots(2, 3, figsize=(11, 7), sharex=True, sharey=True,
                                 layout="constrained")
        for engine, ax in zip(ENGINES, axes.flat):
            rows = predictions.loc[predictions["engine"] == engine]
            mae = metrics.loc[(metrics["engine"] == engine) & (metrics["target"] == target), "MAE"].iat[0]
            ax.scatter(rows[actual], rows[predicted], s=6, alpha=0.18, color="#216783",
                       edgecolors="none")
            ax.plot(limits, limits, linestyle="--", linewidth=1, color="#555555")
            ax.set(xlim=limits, ylim=limits, title=f"Engine {engine} · MAE {mae:.4g}")
            ax.set_aspect("equal")
        fig.suptitle(f"{target} · Leave-One-Engine-Out auf DS05 Development")
        fig.supxlabel("Tatsächlicher Modifikator")
        fig.supylabel("Vorhergesagter Modifikator")
        fig.savefig(out / f"{target}_actual_vs_predicted.png", dpi=170)
        plt.close(fig)


def run(path, out, jobs):
    x, y, predictions, strata = load_sample(path)
    metrics, folds = evaluate(x, y, predictions, jobs)
    group = np.where(metrics["engine"].isin([5, 6]), "5-6", "1-4")
    comparison = (metrics.assign(engine_group=group)
                  .groupby(["target", "engine_group"], as_index=False)
                  .agg(engines=("engine", "size"), macro_MAE=("MAE", "mean"),
                       macro_RMSE=("RMSE", "mean")))

    out.mkdir(parents=True, exist_ok=True)
    for name, table in (("metrics_by_engine", metrics), ("engine_group_comparison", comparison),
                        ("predictions_oof", predictions), ("sampling_cycles", strata)):
        table.to_csv(out / f"{name}.csv", index=False)
    plot_predictions(predictions, metrics, out)
    config = {
        "dataset": str(path.resolve()), "dataset_bytes": path.stat().st_size,
        "split": "dev", "features": [*W, *SENSORS], "targets": TARGETS,
        "target_zero_based_columns": [4, 5], "splitter": "LeaveOneGroupOut",
        "model": "RandomForestRegressor", "model_params": {**FOREST, "n_jobs": jobs},
        "target_transform": "StandardScaler fitted in training fold only",
        "sampling": {
            "cycles_per_engine": int(strata.groupby("engine").size().min()),
            "rows_per_cycle": int(strata["selected_rows"].min()),
            "rule": "rounded evenly spaced cycle ranks and midpoint row ranks",
        },
        "folds": folds, "python": sys.version.split()[0],
        "versions": {lib.__name__: lib.__version__ for lib in (np, pd, h5py, sklearn, matplotlib)},
    }
    (out / "config.json").write_text(json.dumps(config, indent=2), encoding="utf-8")
    print(metrics[["engine", "target", "MAE", "RMSE"]].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    run(args.h5, args.out, args.jobs)
