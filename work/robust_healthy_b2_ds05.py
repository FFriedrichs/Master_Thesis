"""DS05 Development-only LOEO sensitivity of the cross-fitted healthy reference."""
import argparse
from itertools import product
import json
from pathlib import Path
import platform

import healthy_b2_ds05 as pilot
import numpy as np
import pandas as pd

b2 = pilot.b2
WINDOWS = (5, 10, 15)
NEIGHBORS = (5, 15, 30)
PILOT = (10, 15)
FIXED_FLIGHTS = (65, 50)
KEYS = ["h5_row", "engine", "cycle"]


def fixed_sample(unit_cycle, flight_budget):
    """Apply fixed budgets independently to each engine's own metadata."""
    all_rows, strata = [], []
    for engine in b2.ENGINES:
        rows = np.flatnonzero(unit_cycle[:, 0] == engine)
        order = np.argsort(unit_cycle[rows, 1], kind="stable")
        cycles, starts = np.unique(unit_cycle[rows[order], 1], return_index=True)
        if len(cycles) < flight_budget:
            raise ValueError(f"Fixed flight budget exceeds availability for Engine {engine}.")
        flight_rows = np.split(rows[order], starts[1:])
        ranks = np.rint(np.linspace(0, len(cycles) - 1, flight_budget)).astype(int)
        for rank in ranks:
            flight = flight_rows[rank]
            if len(flight) < b2.ROWS_PER_CYCLE:
                raise ValueError(f"Fixed row budget exceeds availability for Engine {engine}.")
            offsets = ((2 * np.arange(b2.ROWS_PER_CYCLE) + 1) * len(flight)) // (2 * b2.ROWS_PER_CYCLE)
            all_rows.append(flight[offsets])
            strata.append({"budget": flight_budget, "engine": engine, "cycle": int(cycles[rank]),
                           "available_rows": len(flight), "selected_rows": b2.ROWS_PER_CYCLE})
    return np.sort(np.concatenate(all_rows)), pd.DataFrame(strata)


def samples(h5_path, baseline_dir):
    x_old, y_old, ids_old, strata_old = b2.load_sample(h5_path)
    cfg = json.loads((baseline_dir / "config.json").read_text(encoding="utf-8"))
    old = pd.read_csv(baseline_dir / "predictions_oof.csv", float_precision="round_trip")
    pilot.physics.verify_baseline(cfg, old, ids_old, y_old, strata_old, h5_path, baseline_dir)
    with b2.h5py.File(h5_path, "r") as h5:
        unit_cycle = h5["A_dev"][:, :2]
        row_sets, strata = zip(*(fixed_sample(unit_cycle, size) for size in FIXED_FLIGHTS))
        np.testing.assert_array_equal(row_sets[0], ids_old["h5_row"])
        pd.testing.assert_frame_equal(
            strata[0].drop(columns="budget").reset_index(drop=True), strata_old
        )
        rows = np.union1d(*row_sets)
        x = np.column_stack([b2.read_rows(h5[name], rows, slice(None))
                             for name in ("W_dev", "X_s_dev")])
        y = b2.read_rows(h5["T_dev"], rows, slice(4, 6))

    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("Non-finite Development data in fixed sample.")
    ids = pd.DataFrame(unit_cycle[rows], columns=["engine", "cycle"], dtype=int)
    ids.insert(0, "h5_row", rows)
    at65, at50 = (np.searchsorted(rows, selected) for selected in row_sets)
    np.testing.assert_array_equal(x[at65], x_old)
    np.testing.assert_array_equal(y[at65], y_old)
    return cfg, old, x, y, ids, at65, at50, pd.concat(strata, ignore_index=True)


def reference(w, sensors, early, k):
    scaler = b2.StandardScaler().fit(w[early])
    knn = pilot.KNeighborsRegressor(n_neighbors=k, weights="distance", algorithm="kd_tree")
    return scaler, knn.fit(scaler.transform(w[early]), sensors[early])


def calibrate(w, units, early, scaler, k):
    """Pilot-compatible cross-engine healthy distance calibration."""
    scaled = scaler.transform(w[early])
    distances = np.empty(len(early))
    for engine in np.unique(units[early]):
        own = units[early] == engine
        nn = pilot.NearestNeighbors(n_neighbors=k, algorithm="kd_tree").fit(scaled[~own])
        distances[own] = nn.kneighbors(scaled[own])[0][:, -1]
    return np.quantile(distances, pilot.DISTANCE_QUANTILE)


def reference_design(x, ids, train, held, window, k, equal_size):
    w, sensors = x[:, :len(b2.W)], x[:, len(b2.W):]
    units, cycles = ids["engine"].to_numpy(), ids["cycle"].to_numpy()
    train_engines = np.unique(units[train])
    held_engine, = np.unique(units[held])
    if len(train_engines) != 5 or held_engine in train_engines:
        raise ValueError("Invalid LOEO engine separation.")
    if np.any(cycles[train] < 1):
        raise ValueError("Expected DS05 cycle numbering starting at 1.")
    early = train[cycles[train] <= window]
    if not np.array_equal(np.unique(units[early]), train_engines):
        raise ValueError("A training engine has no selected early rows.")

    train_r = np.empty_like(sensors[train])
    held_sets, refs = {}, []
    for engine in train_engines:
        subset = early[units[early] != engine]
        fit_scale, fit_knn = reference(w, sensors, subset, k)
        own = units[train] == engine
        train_w = fit_scale.transform(w[train[own]])
        train_r[own] = sensors[train[own]] - fit_knn.predict(train_w)
        refs.append((f"train_engine_{engine}", subset))
        if equal_size:
            held_sets[f"R4_omit{engine}"] = (subset, fit_scale, fit_knn)
    scaler, knn = reference(w, sensors, early, k)
    threshold = calibrate(w, units, early, scaler, k)
    held_sets["R"] = (early, scaler, knn)

    train_x = np.column_stack([w[train], train_r])
    eval_x, diagnostics = {}, {}
    for kind, (pool, transform, regressor) in held_sets.items():
        w_std = transform.transform(w[held])
        residual = sensors[held] - regressor.predict(w_std)
        eval_x[kind] = np.column_stack([w[held], residual])
        distance = regressor.kneighbors(w_std)[0][:, -1]
        outside = (w[held] < w[pool].min(axis=0)) | (w[held] > w[pool].max(axis=0))
        diagnostics[kind] = {"distance": distance, "threshold": threshold,
                             "remote": distance > threshold, "outside": outside.any(axis=1)}
        refs.append((f"held_{kind}", pool))
    return train_x, eval_x, diagnostics, refs


def write_csv(frame, path):
    temporary = path.with_suffix(".tmp")
    frame.to_csv(temporary, index=False)
    temporary.replace(path)


def run(h5_path, baseline_dir, pilot_dir, out):
    out.mkdir(parents=True, exist_ok=True)
    checkpoints = out / "checkpoints"
    checkpoints.mkdir(exist_ok=True)
    cfg, old, x, y, ids, at65, at50, strata = samples(h5_path, baseline_dir)
    pilot_cfg = json.loads((pilot_dir / "experiment_config.json").read_text(encoding="utf-8"))
    if pilot_cfg["baseline"] != cfg or (pilot_cfg["reference_cycle_max"], pilot_cfg["reference_k"]) != PILOT:
        raise ValueError("Healthy pilot configuration differs.")
    prior = pd.read_csv(pilot_dir / "predictions_oof.csv", float_precision="round_trip")
    pd.testing.assert_frame_equal(prior[KEYS], ids.iloc[at65][KEYS].reset_index(drop=True))
    np.testing.assert_array_equal(prior[[f"actual_{t}" for t in b2.TARGETS]], y[at65])
    a_cols = [f"pred_{t}" for t in b2.TARGETS]
    np.testing.assert_allclose(prior[[pilot.prediction_col(pilot.VARIANTS[0], t)
                                      for t in b2.TARGETS]], old[a_cols], rtol=0, atol=1e-13)
    prior_r = prior[[pilot.prediction_col(pilot.VARIANTS[2], t) for t in b2.TARGETS]].to_numpy()
    prior_diag = pd.read_csv(pilot_dir / "coverage_rows.csv", float_precision="round_trip")
    pd.testing.assert_frame_equal(prior_diag[KEYS], prior[KEYS])
    protected = {key: value for key, value in cfg.items() if key != "dataset"}
    settings = {
        "baseline": protected, "source_file": h5_path.name,
        "windows": WINDOWS, "neighbors": NEIGHBORS, "fixed_flights": FIXED_FLIGHTS,
        "fixed_sampling_rule": "Each engine separately, fixed 65 or 50 flight ranks, 64 midpoint rows; smaller availability aborts.",
        "reference_window": "First 5/10/15 chronological DS05 cycles by cycle number, using selected sample rows.",
        "reference": "Euclidean KD-tree kNN, distance-weighted, each scaler fit on its reference rows.",
        "coverage": "Fold-local 95th percentile of early held-by-engine kth distances with the five-engine scaler; "
                    "use own setting for R and the R10/15 threshold for R4. Coverage is post hoc.",
        "four_engine_control": "Reuse identical training residuals and fitted RF, predict with each of five "
                               "four-engine references separately, plus prediction mean as supplementary result.",
        "evaluation": "Train65/eval65; train50 on union of eval65 and eval50 held rows (reported separately).",
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                     "sklearn": b2.sklearn.__version__, "h5py": b2.h5py.__version__},
    }
    settings_path = out / "config.json"
    payload = json.dumps(settings, indent=2)
    if settings_path.exists() and settings_path.read_text() != payload:
        raise ValueError("Configuration changed. Use a new output directory.")
    settings_path.write_text(payload)
    write_csv(strata, out / "sampling_cycles.csv")
    units = ids["engine"].to_numpy()
    folds = []
    for budget, selected in zip(FIXED_FLIGHTS, (at65, at50)):
        for tr, val in b2.LeaveOneGroupOut().split(x[selected], groups=units[selected]):
            train, held_native = selected[tr], selected[val]
            engine, = np.unique(units[held_native])
            held = held_native if budget == 65 else np.flatnonzero(units == engine)
            a_pos = np.searchsorted(at65, held) if budget == 65 else None
            if budget == 65:
                fold = {"held_out_engine": int(engine), "train_engines": np.unique(units[train]).tolist(),
                        "n_train": len(train), "n_evaluated": len(held)}
                if fold not in cfg["folds"]:
                    raise ValueError("Fixed 65 sample no longer matches the original LOEO folds.")
                a_pred = old[a_cols].to_numpy()[a_pos]
            else:
                checkpoint = checkpoints / f"A_{budget}_e{engine}.npy"
                if not checkpoint.exists():
                    a_pred = pilot.predict_rf(x[train], y[train], x[held], cfg["model_params"])
                    np.save(checkpoint.with_suffix(".tmp.npy"), a_pred)
                    checkpoint.with_suffix(".tmp.npy").replace(checkpoint)
                a_pred = np.load(checkpoint)
                print(f"A fixed {budget}, Engine {engine} complete", flush=True)

            design = product(WINDOWS, NEIGHBORS) if budget == 65 else (PILOT,)
            for window, k in design:
                equal = budget == 65 and (window, k) == PILOT
                stem = f"R_{budget}_w{window}_k{k}_e{engine}"
                checkpoint = checkpoints / f"{stem}.csv.gz"
                reference_file = checkpoints / f"{stem}_refs.csv"
                if checkpoint.exists() and reference_file.exists():
                    continue

                train_x, eval_x, diagnostic, refs = reference_design(
                    x, ids, train, held, window, k, equal
                )
                pred = pilot.predict_rf(train_x, y[train], np.vstack(list(eval_x.values())),
                                        cfg["model_params"])
                predictions = dict(zip(eval_x, np.split(pred, len(eval_x))))
                if equal:
                    np.testing.assert_allclose(predictions["R"], prior_r[a_pos], rtol=0, atol=1e-12)
                    np.testing.assert_allclose(diagnostic["R"]["distance"],
                                               prior_diag["distance_k"].to_numpy()[a_pos],
                                               rtol=0, atol=1e-12)
                    np.testing.assert_array_equal(diagnostic["R"]["remote"],
                                                  prior_diag["remote"].to_numpy()[a_pos])
                result = ids.iloc[held].copy().assign(
                    budget=budget, window=window, k=k, eval65=np.isin(held, at65),
                    eval50=np.isin(held, at50), n_train=len(train)
                )
                for j, target in enumerate(b2.TARGETS):
                    result[f"actual_{target}"] = y[held, j]
                    result[f"train_min_{target}"] = y[train, j].min()
                    result[f"train_max_{target}"] = y[train, j].max()
                    result[f"A_{target}"] = a_pred[:, j]
                    for name, estimate in predictions.items():
                        result[f"{name}_{target}"] = estimate[:, j]
                for name, diag in diagnostic.items():
                    for field, value in diag.items():
                        result[f"{name}_{field}"] = value
                if equal:
                    for j, target in enumerate(b2.TARGETS):
                        result[f"R4_mean_{target}"] = np.mean(
                            [estimate[:, j] for name, estimate in predictions.items() if name != "R"], axis=0
                        )
                ref_rows = []
                for purpose, rows in refs:
                    for ref_engine, group in ids.iloc[rows].groupby("engine"):
                        ref_rows.append({"budget": budget, "engine": int(engine), "window": window, "k": k,
                                         "purpose": purpose, "reference_engine": int(ref_engine),
                                         "n": len(group), "cycles": group["cycle"].nunique(),
                                         "first_cycle": group["cycle"].min(), "last_cycle": group["cycle"].max()})
                if not np.isfinite(result.select_dtypes(include="number").to_numpy()).all():
                    raise ValueError("Non-finite predictions or diagnostics.")
                write_csv(pd.DataFrame(ref_rows), reference_file)
                temporary = checkpoint.with_name(f"{stem}.tmp.csv.gz")
                result.to_csv(temporary, index=False)
                temporary.replace(checkpoint)
                print(f"{stem} complete", flush=True)
            folds.append({"budget": budget, "engine": int(engine), "n_train": len(train),
                          "n_val_native": len(held_native), "n_val_union": len(held)})
    write_csv(pd.DataFrame(folds), out / "folds.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("h5", "baseline", "pilot", "out"):
        parser.add_argument(f"--{key}", required=True, type=Path)
    args = parser.parse_args()
    run(args.h5, args.baseline, args.pilot, args.out)
