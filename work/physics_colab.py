"""B2: physikalische Features aus messbaren DS05-Development-Sensoren."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/content/drive/MyDrive/Masterarbeit/NCMAPSS")
SOURCE = ROOT / "B2_DS05_RF"
OUT = ROOT / "B2_DS05_Physics"
H5 = Path("/content/NCMAPSS/data/data_set/N-CMAPSS_DS05.h5")
if not H5.is_file():
    H5 = ROOT / "N-CMAPSS_DS05.h5"
sys.path.insert(0, str(ROOT))
import train_b2_ds05 as b2
import matplotlib.pyplot as plt

A, B = "A Rohsensoren", "B Alle vier"
REF_K = 288.15
FEATURES = ("T30/T24", "T30−T24", "Nc korrigiert", "Ps30/P24")
VARIANTS = {A: (), B: FEATURES, **{f"C {f}": (f,) for f in FEATURES}}
BINS = [-np.inf, -0.04, -0.02, -0.01, np.inf]
BANDS = ["≤−0,04", "bis −0,02", "bis −0,01", ">−0,01"]


def predict(h5, source):
    cfg = json.loads((source / "config.json").read_text(encoding="utf-8"))
    old = pd.read_csv(source / "predictions_oof.csv", float_precision="round_trip")
    x, y, ids, strata = b2.load_sample(h5)
    pd.testing.assert_frame_equal(old[ids.columns], ids, check_dtype=False)
    pd.testing.assert_frame_equal(
        pd.read_csv(source / "sampling_cycles.csv"), strata, check_dtype=False
    )
    np.testing.assert_array_equal(old[[f"actual_{t}" for t in b2.TARGETS]], y)
    expected = {
        "split": "dev", "splitter": "LeaveOneGroupOut",
        "features": [*b2.W, *b2.SENSORS], "targets": list(b2.TARGETS),
        "target_zero_based_columns": [4, 5], "dataset_bytes": h5.stat().st_size,
        "model": "RandomForestRegressor",
    }
    if (any(cfg.get(key) != value for key, value in expected.items())
            or any(cfg["model_params"].get(k) != v for k, v in b2.FOREST.items())):
        raise ValueError("Die gespeicherte Baseline-Konfiguration weicht ab.")

    # N-CMAPSS, Tabelle 5: T24/T30 in °R, Nc in rpm, P24/Ps30 in psia.
    raw = dict(zip(cfg["features"], x.T))
    t24, t30 = raw["T24"] / 1.8, raw["T30"] / 1.8
    if np.any((t24 <= 0) | (t30 <= 0) | (raw["Nc"] <= 0)
              | (raw["P24"] <= 0) | (raw["Ps30"] <= 0)):
        raise ValueError("Ungültige absolute Temperatur, Drehzahl oder Druckwerte.")
    derived = dict(zip(FEATURES, (
        t30 / t24, t30 - t24, raw["Nc"] / np.sqrt(t24 / REF_K),
        raw["Ps30"] / raw["P24"],
    )))

    oof = ids.copy()
    for target in b2.TARGETS:
        oof[f"actual_{target}"] = old[f"actual_{target}"]
        oof[f"{A} | {target}"] = old[f"pred_{target}"]
    for variant, names in VARIANTS.items():
        if variant == A:
            continue
        print(variant, flush=True)
        augmented = np.column_stack([x, *(derived[name] for name in names)])
        fitted = ids.copy()
        _, folds = b2.evaluate(augmented, y, fitted, cfg["model_params"]["n_jobs"])
        if folds != cfg["folds"]:
            raise ValueError(f"Abweichender Fold in {variant}.")
        for target in b2.TARGETS:
            oof[f"{variant} | {target}"] = fitted[f"pred_{target}"]
    return oof, cfg


def summarize(rows, keys):
    table = rows.groupby(keys, observed=True, sort=False).agg(
        n=("error", "size"), n_flights=("flight", "nunique"),
        MAE=("absolute", "mean"), MSE=("squared", "mean"), Bias=("error", "mean"),
        sum_abs=("absolute", "sum"), sum_sq=("squared", "sum"),
        range_floor_MAE=("floor", "mean"),
    ).reset_index()
    table["RMSE"] = np.sqrt(table.pop("MSE"))
    return table


def report(oof, cfg, out):
    ranges, groups = [], []
    for fold in cfg["folds"]:
        engine = fold["held_out_engine"]
        train = oof["engine"].isin(fold["train_engines"])
        held = oof["engine"].eq(engine)
        for target in b2.TARGETS:
            col = f"actual_{target}"
            train_y = oof.loc[train, col]
            actual = oof.loc[held, col].to_numpy()
            low, high = train_y.min(), train_y.max()
            below, above = actual < low, actual > high
            floor = np.abs(actual - np.clip(actual, low, high))
            ranges.append({
                "engine": engine, "target": target, "train_n": len(train_y),
                "validation_n": len(actual), "train_min": low, "train_max": high,
                "validation_min": actual.min(), "validation_max": actual.max(),
                "n_below": below.sum(), "n_above": above.sum(),
                "range_floor_MAE": floor.mean(),
            })
            for variant in VARIANTS:
                prediction = oof.loc[held, f"{variant} | {target}"].to_numpy()
                if (not np.isfinite(prediction).all()
                        or np.any((prediction < low - 1e-12) | (prediction > high + 1e-12))):
                    raise ValueError(f"Ungültige Vorhersage in {variant}, Engine {engine}.")
                error = prediction - actual
                groups.append(pd.DataFrame({
                    "variant": variant, "target": target, "engine": engine,
                    "flight": engine * 10_000 + oof.loc[held, "cycle"].to_numpy(),
                    "band": pd.cut(actual, BINS, labels=BANDS),
                    "zone": np.select([below, above], ["below", "above"], default="within"),
                    "error": error, "absolute": np.abs(error), "squared": error**2,
                    "floor": floor,
                }))

    rows = pd.concat(groups, ignore_index=True)
    key = ["variant", "target"]
    per_engine = summarize(rows, key + ["engine"])
    baseline = per_engine.loc[per_engine["variant"].eq(A)]
    per_engine = per_engine.merge(
        baseline[["target", "engine", "MAE", "RMSE"]],
        on=["target", "engine"], suffixes=("", "_A"), validate="many_to_one",
    )
    macro = per_engine.groupby(key, sort=False)[
        ["MAE", "RMSE", "Bias", "MAE_A", "RMSE_A"]
    ].mean().reset_index()
    for metric in ("MAE", "RMSE"):
        for table in (per_engine, macro):
            table[f"{metric}_gain_pct"] = 100 * (1 - table[metric] / table[f"{metric}_A"])

    severity = summarize(rows, key + ["engine", "band"])
    zones = summarize(rows, key + ["engine", "zone"])
    for col in ("sum_abs", "sum_sq"):
        zones[f"{col}_share_pct"] = 100 * zones[col] / zones.groupby(key + ["engine"])[col].transform("sum")
    fold_ranges = pd.DataFrame(ranges)
    flow = per_engine.loc[per_engine["target"].eq("HPC_flow_mod") & per_engine["engine"].isin([5, 6])]
    out.mkdir(parents=True, exist_ok=True)
    for name, table in {
        "predictions_oof": oof, "metrics_by_engine": per_engine, "metrics_macro": macro,
        "severity_by_engine": severity, "severity_pooled": summarize(rows, key + ["band"]),
        "fold_target_ranges": fold_ranges, "errors_by_range_position": zones,
        "severity_and_range_by_engine": summarize(rows, key + ["engine", "band", "zone"]),
        "flow_engines_5_6": flow,
    }.items():
        table.to_csv(out / f"{name}.csv", index=False)

    fig, axs = plt.subplots(1, 2, figsize=(11, 4), sharex=True, layout="constrained")
    for ax, target in zip(axs, b2.TARGETS):
        labels = list(VARIANTS)[1:]
        gain = macro.loc[macro["target"].eq(target)].set_index("variant").loc[labels, "MAE_gain_pct"]
        ax.barh(labels, gain, color=np.where(gain >= 0, "#216783", "#bd6843"))
        ax.axvline(0, color="0.4")
        ax.invert_yaxis()
        ax.set(title=target, xlabel="MAE-Verbesserung gegenüber A (%)")
    fig.savefig(out / "macro_mae_comparison.png", dpi=170)
    plt.close(fig)

    fig, axs = plt.subplots(2, 2, figsize=(11, 7), sharex=True, layout="constrained")
    for i, engine in enumerate((5, 6)):
        data = severity.loc[severity["target"].eq("HPC_flow_mod") & severity["engine"].eq(engine)]
        for ax, metric in zip(axs[i], ("MAE", "Bias")):
            for variant in (A, B):
                scores = data.loc[data["variant"].eq(variant)].set_index("band").reindex(BANDS)
                ax.plot(BANDS, scores[metric], "o-", label=variant)
            ax.axhline(0, color="0.55", linewidth=0.7)
            ax.set(title=f"Engine {engine} · {metric}")
        axs[i, 0].legend()
    fig.supxlabel("Klasse des tatsächlichen HPC_flow_mod")
    fig.savefig(out / "flow_engines_5_6.png", dpi=170)
    plt.close(fig)

    values = fold_ranges.loc[fold_ranges["target"].eq("HPC_flow_mod")]
    fig, ax = plt.subplots(figsize=(8.5, 4.3), layout="constrained")
    for group, offset, label, color in (("train", -0.12, "Training", "#92a8b3"),
                                        ("validation", 0.12, "Validierung", "#216783")):
        ax.hlines(values["engine"] + offset, values[f"{group}_min"],
                  values[f"{group}_max"], linewidth=4, label=label, color=color)
    ax.set(yticks=b2.ENGINES, ylabel="Ausgelassene Engine", xlabel="HPC_flow_mod")
    ax.invert_yaxis()
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    fig.savefig(out / "flow_target_ranges.png", dpi=170)
    plt.close(fig)
    return macro


def run():
    oof, cfg = predict(H5, SOURCE)
    macro = report(oof, cfg, OUT)
    details = {
        "baseline": cfg, "variants": VARIANTS, "T_ref_K": REF_K,
        "sensor_units": {"T24": "°R", "T30": "°R", "Nc": "rpm", "P24": "psia", "Ps30": "psia"},
        "conversion_K_per_R": 1 / 1.8, "temperature_difference_unit": "K",
        "pressure_indicator": "statischer HPC-Austrittsdruck / Eintrittsgesamtdruck",
        "unit_source": "https://doi.org/10.3390/data6010005",
        "T_ref_source": "https://ntrs.nasa.gov/api/citations/19770009539/downloads/19770009539.pdf",
        "severity_cutpoints": BINS[1:-1], "bias": "Vorhersage minus Istwert",
        "versions": {"numpy": np.__version__, "pandas": pd.__version__,
                     "sklearn": b2.sklearn.__version__},
    }
    (OUT / "experiment_config.json").write_text(
        json.dumps(details, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(macro.to_string(index=False))


if __name__ == "__main__":
    run()
