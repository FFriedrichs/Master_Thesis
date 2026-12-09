"""Healthy reference and cross-fitted sensor residuals on the fixed DS05 B2 sample."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.neighbors import KNeighborsRegressor, NearestNeighbors

import fit_physics_b2 as physics

b2 = physics.b2
K = 15
EARLY_MAX_CYCLE = 10
LATE_FRACTION = 0.15
DISTANCE_QUANTILE = 0.95
VARIANTS = ("A Rohsensoren", "B Vier Physikfeatures", "R Betriebsgrößen + Residuen",
            "AR Rohsensoren + Residuen")


def fit_reference(w, sensors, reference):
    if len(reference) < K:
        raise ValueError("Zu wenige frühe Referenzmessungen.")
    scaler = b2.StandardScaler().fit(w[reference])
    model = KNeighborsRegressor(n_neighbors=K, weights="distance", algorithm="kd_tree")
    model.fit(scaler.transform(w[reference]), sensors[reference])
    return scaler, model


def coverage(w, train_ids, healthy_ids, held, scaler, model):
    healthy_w = scaler.transform(w[healthy_ids])
    healthy_engines = train_ids[healthy_ids]
    calibration = np.empty(len(healthy_ids))
    for engine in np.unique(healthy_engines):
        own = healthy_engines == engine
        nn = NearestNeighbors(n_neighbors=K, algorithm="kd_tree").fit(healthy_w[~own])
        calibration[own] = nn.kneighbors(healthy_w[own])[0][:, -1]
    threshold = float(np.quantile(calibration, DISTANCE_QUANTILE))
    distance = model.kneighbors(scaler.transform(w[held]))[0][:, -1]
    below, above = w[held] < w[healthy_ids].min(axis=0), w[held] > w[healthy_ids].max(axis=0)
    outside = below | above
    return distance, threshold, outside


def evaluate_reference(w, sensors, ids, train, held):
    units, cycles = ids["engine"].to_numpy(), ids["cycle"].to_numpy()
    healthy = train[cycles[train] <= EARLY_MAX_CYCLE]
    if len(np.unique(units[healthy])) != 5:
        raise ValueError("Ein Trainings-Triebwerk fehlt in der frühen Referenz.")
    xref = np.empty((len(train), sensors.shape[1]))
    for engine in np.unique(units[train]):
        use = np.flatnonzero(units[train] == engine)
        reference = healthy[units[healthy] != engine]
        scaler, model = fit_reference(w, sensors, reference)
        xref[use] = model.predict(scaler.transform(w[train[use]]))

    scaler, model = fit_reference(w, sensors, healthy)
    expected = model.predict(scaler.transform(w[held]))
    distance, threshold, outside = coverage(w, units, healthy, held, scaler, model)
    start, end = cycles[held].min(), cycles[held].max()
    diagnostics = ids.iloc[held].copy()
    diagnostics["early"] = cycles[held] <= EARLY_MAX_CYCLE
    diagnostics["late"] = cycles[held] >= end - LATE_FRACTION * (end - start)
    diagnostics["distance_k"] = distance
    diagnostics["distance_threshold"] = threshold
    diagnostics["remote"] = distance > threshold
    for j, name in enumerate(b2.W):
        diagnostics[f"outside_{name}"] = outside[:, j]
    diagnostics["outside_any"] = outside.any(axis=1)
    test_residual = sensors[held] - expected
    early = diagnostics["early"].to_numpy()
    center = np.median(sensors[healthy], axis=0)
    scale = sensors[healthy].std(axis=0)
    early_errors = np.abs(test_residual[early]).mean(axis=0)
    median_errors = np.abs(sensors[held][early] - center).mean(axis=0)
    sensor_report = pd.DataFrame({
        "engine": int(units[held][0]), "sensor": b2.SENSORS,
        "early_n": int(early.sum()), "reference_n": len(healthy),
        "reference_flights": len(ids.iloc[healthy][["engine", "cycle"]].drop_duplicates()),
        "health_train_sensor_sd": scale, "early_reference_MAE": early_errors,
        "early_constant_median_MAE": median_errors,
        "early_reference_MAE_over_sd": early_errors / scale,
        "early_constant_MAE_over_sd": median_errors / scale,
    })
    train_residual = sensors[train] - xref
    return train_residual, test_residual, diagnostics, sensor_report


def predict_rf(train_features, y_train, test_features, params):
    model = b2.TransformedTargetRegressor(
        regressor=b2.RandomForestRegressor(**params),
        transformer=b2.StandardScaler(),
    )
    model.fit(train_features, y_train)
    return model.predict(test_features)


def prediction_col(variant, target):
    return f"{variant} | {target}"


def run(h5, source, prior, out):
    cfg = json.loads((source / "config.json").read_text(encoding="utf-8"))
    prior_cfg = json.loads((prior / "experiment_config.json").read_text(encoding="utf-8"))
    for key in ("split", "features", "targets", "folds", "model_params", "sampling"):
        if prior_cfg["baseline"][key] != cfg[key]:
            raise ValueError(f"Abweichende Vorlauf-Konfiguration: {key}.")
    old = pd.read_csv(source / "predictions_oof.csv", float_precision="round_trip")
    previous = pd.read_csv(prior / "predictions_oof.csv", float_precision="round_trip")
    x, y, ids, strata = b2.load_sample(h5)
    physics.verify_baseline(cfg, old, ids, y, strata, h5, source)
    pd.testing.assert_frame_equal(previous[ids.columns], ids, check_dtype=False)
    np.testing.assert_array_equal(previous[[f"actual_{t}" for t in b2.TARGETS]], y)
    for target in b2.TARGETS:
        np.testing.assert_allclose(previous[f"A Rohsensoren | {target}"], old[f"pred_{target}"],
                                   rtol=0, atol=1e-13)

    w, sensors = x[:, :len(b2.W)], x[:, len(b2.W):]
    groups = ids["engine"].to_numpy()
    oof = ids.copy()
    updates = [np.full_like(y, np.nan), np.full_like(y, np.nan)]
    coverage_rows, sensor_rows, residual_rows, folds = [], [], [], []
    for train, held in b2.LeaveOneGroupOut().split(w, groups=groups):
        engine = int(groups[held][0])
        fold = {"held_out_engine": engine, "train_engines": np.unique(groups[train]).tolist(),
                "n_train": len(train), "n_evaluated": len(held)}
        if fold not in cfg["folds"]:
            raise ValueError(f"Abweichender Fold für Engine {engine}.")
        folds.append(fold)
        train_r, held_r, diag, sensor_report = evaluate_reference(w, sensors, ids, train, held)
        for i, data in enumerate((w, x)):
            updates[i][held] = predict_rf(
                np.column_stack([data[train], train_r]), y[train],
                np.column_stack([data[held], held_r]), cfg["model_params"],
            )
        coverage_rows.append(diag)
        sensor_rows.append(sensor_report)
        residual_rows.append(pd.concat([
            ids.iloc[held], pd.DataFrame(held_r, index=held, columns=b2.SENSORS)
        ], axis=1))
        print(f"Engine {engine} abgeschlossen, Referenzzeilen {sensor_report.reference_n.iat[0]}.",
              flush=True)
    if folds != cfg["folds"] or not all(np.isfinite(values).all() for values in updates):
        raise ValueError("Fold-Reihenfolge bzw. Vorhersagen unvollständig.")

    for j, target in enumerate(b2.TARGETS):
        oof[f"actual_{target}"] = y[:, j]
        oof[prediction_col(VARIANTS[0], target)] = old[f"pred_{target}"]
        oof[prediction_col(VARIANTS[1], target)] = previous[f"B Alle vier | {target}"]
        for variant, prediction in zip(VARIANTS[2:], updates):
            oof[prediction_col(variant, target)] = prediction[:, j]

    out.mkdir(parents=True, exist_ok=True)
    save = {
        "predictions_oof": oof,
        "coverage_rows": pd.concat(coverage_rows).sort_index(),
        "reference_early_by_sensor": pd.concat(sensor_rows, ignore_index=True),
        "sensor_residuals_oof": pd.concat(residual_rows).sort_index(),
    }
    for name, table in save.items():
        temporary = out / f"{name}.tmp"
        table.to_csv(temporary, index=False)
        temporary.replace(out / f"{name}.csv")
    settings = {
        "baseline": cfg, "variants": list(VARIANTS), "reference_k": K,
        "reference_method": "Euclidean kNN, distance weighting, standardized W",
        "reference_cycle_max": EARLY_MAX_CYCLE, "late_cycle_span_fraction": LATE_FRACTION,
        "coverage_threshold_quantile": DISTANCE_QUANTILE,
        "coverage_calibration": "15th-neighbor distance in training healthy data, excluding engine "
                                "of the queried point, using fixed outer-fold healthy scaler",
        "residual_training": "out-of-engine reference on other four engines in outer training fold",
        "residual_validation": "reference on all five outer training engines",
        "versions": {"numpy": np.__version__, "pandas": pd.__version__,
                     "sklearn": b2.sklearn.__version__},
    }
    (out / "experiment_config.json").write_text(json.dumps(settings, ensure_ascii=False, indent=2),
                                                encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for path in ("h5", "source", "prior", "out"):
        parser.add_argument(f"--{path}", required=True, type=Path)
    args = parser.parse_args()
    run(args.h5, args.source, args.prior, args.out)
