"""Vollständiger 2^4-Feature-Vergleich mit den bestehenden B2-LOEO-Folds."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import fit_physics_b2 as physics

b2 = physics.b2
FEATURES = physics.FEATURES
RAW = (*b2.W, *b2.SENSORS)
BLOCKS = {
    "Temperatur T24/T30": ("T24", "T30"),
    "Core-Drehzahl Nc": ("Nc",),
    "Druck P24/Ps30": ("P24", "Ps30"),
    "Alle fünf Quellsensoren": ("T24", "T30", "Nc", "P24", "Ps30"),
}
REPEATS = 5


def names_for(mask):
    return tuple(name for i, name in enumerate(FEATURES) if mask & (1 << i))


def augment(raw, names):
    if not names:
        return raw
    derived = physics.feature_columns(raw)
    return np.column_stack([raw, *(derived[name] for name in names)])


def errors(actual, prediction):
    difference = prediction - actual
    return np.abs(difference).mean(axis=0), np.sqrt((difference ** 2).mean(axis=0))


def save_csv(table, path):
    temp = path.with_suffix(".tmp")
    table.to_csv(temp, index=False)
    temp.replace(path)


def load_sources(h5, source, prior):
    cfg = json.loads((source / "config.json").read_text(encoding="utf-8"))
    first = json.loads((prior / "experiment_config.json").read_text(encoding="utf-8"))
    old = pd.read_csv(source / "predictions_oof.csv", float_precision="round_trip")
    cached = pd.read_csv(prior / "predictions_oof.csv", float_precision="round_trip")
    x, y, ids, strata = b2.load_sample(h5)
    physics.verify_baseline(cfg, old, ids, y, strata, h5, source)
    for key in ("split", "features", "targets", "model_params", "folds", "sampling", "versions"):
        if first["baseline"][key] != cfg[key]:
            raise ValueError(f"Abweichende Vorkonfiguration: {key}.")
    pd.testing.assert_frame_equal(cached[ids.columns], ids, check_dtype=False)
    actual = [f"actual_{t}" for t in b2.TARGETS]
    np.testing.assert_array_equal(cached[actual], y)
    for t in b2.TARGETS:
        np.testing.assert_allclose(cached[physics.prediction_col("A Rohsensoren", t)],
                                   old[f"pred_{t}"], atol=1e-13, rtol=0)
    previous = {}
    for label, features in physics.VARIANTS.items():
        mask = sum(1 << FEATURES.index(name) for name in features)
        values = cached[[physics.prediction_col(label, t) for t in b2.TARGETS]].to_numpy()
        if not np.isfinite(values).all():
            raise ValueError(f"Unvollständiger Vorlauf: {label}.")
        previous[mask] = values
    groups = ids["engine"].to_numpy()
    splits = list(b2.LeaveOneGroupOut().split(x, groups=groups))
    reconstructed = [
        {"held_out_engine": int(groups[held][0]),
         "train_engines": np.unique(groups[train]).tolist(),
         "n_train": len(train), "n_evaluated": len(held)}
        for train, held in splits
    ]
    if reconstructed != cfg["folds"]:
        raise ValueError("Die rekonstruierten Folds weichen ab.")
    return cfg, x, y, ids, splits, previous


def operating_cells(train_raw, held_raw):
    # Tertile aus dem jeweiligen Training. Die Reihenfolge entspricht W_dev.
    edges = np.quantile(train_raw[:, :len(b2.W)], [1 / 3, 2 / 3], axis=0)
    groups = np.zeros(len(held_raw), dtype=int)
    for j, column in enumerate(held_raw[:, :len(b2.W)].T):
        groups = 3 * groups + np.searchsorted(edges[:, j], column, side="right")
    return [np.flatnonzero(groups == code) for code in np.unique(groups)]


def permutation(model, names, train_raw, held_raw, actual, predicted, engine):
    cells = operating_cells(train_raw, held_raw)
    baseline_mae, baseline_rmse = errors(actual, predicted)
    rng = np.random.default_rng(20261130 + engine)
    permutations = []
    for _ in range(REPEATS):
        shuffled = np.arange(len(held_raw))
        for cell in cells:
            shuffled[cell] = rng.permutation(cell)
        permutations.append(shuffled)

    outputs = []
    for group, sensors in BLOCKS.items():
        columns = [RAW.index(sensor) for sensor in sensors]
        for repeat, shuffled in enumerate(permutations, start=1):
            changed = held_raw.copy()
            changed[:, columns] = held_raw[shuffled][:, columns]
            mae, rmse = errors(actual, model.predict(augment(changed, names)))
            for j, target in enumerate(b2.TARGETS):
                outputs.append({
                    "target": target, "group": group, "repeat": repeat,
                    "mae_increase": mae[j] - baseline_mae[j],
                    "rmse_increase": rmse[j] - baseline_rmse[j],
                    "shuffled_rows": int((shuffled != np.arange(len(shuffled))).sum()),
                })
    return outputs


def train_fold(mask, names, augmented, x, y, train, held, engine, forest, old, folder):
    stem = folder / f"mask_{mask:02d}_engine_{engine}"
    points = stem.with_suffix(".npz")
    if points.is_file():
        with np.load(points) as artifact:
            return artifact["predicted"].copy()

    model = b2.TransformedTargetRegressor(
        regressor=b2.RandomForestRegressor(**forest), transformer=b2.StandardScaler(),
    )
    model.fit(augmented[train], y[train])
    prediction = model.predict(augmented[held])
    if old is not None:
        np.testing.assert_allclose(old[held], prediction, atol=1e-13, rtol=0)
    mdi = pd.DataFrame({
        "mask": mask, "engine": engine, "feature": [*RAW, *names],
        "derived": [False] * len(RAW) + [True] * len(names),
        "mdi": model.regressor_.feature_importances_,
    })
    save_csv(mdi, stem.with_suffix(".mdi.csv"))
    if mask in (0, 15):
        values = permutation(model, names, x[train], x[held], y[held], prediction, engine)
        save_csv(pd.DataFrame(values).assign(mask=mask, engine=engine),
                 stem.with_suffix(".permutation.csv"))
    with stem.with_suffix(".tmp").open("wb") as file:
        np.savez_compressed(file, predicted=prediction)
    stem.with_suffix(".tmp").replace(points)
    print(f"Kombination {mask:02d} | Engine {engine} abgeschlossen", flush=True)
    return prediction


def run(h5, source, prior, out):
    cfg, x, y, ids, splits, previous = load_sources(h5, source, prior)
    metadata = {
        "baseline": cfg,
        "features": list(FEATURES),
        "temperature_reference_K": physics.TEMP_REF_K,
        "combinations": {str(m): list(names_for(m)) for m in range(16)},
        "reused_predictions": sorted(previous),
        "permutation_blocks": {k: list(v) for k, v in BLOCKS.items()},
        "permutation_repeats": REPEATS,
        "permutation_seed_base": 20261130,
        "permutation_strata": "Tertiles of alt, Mach, TRA and T2 fitted on training fold",
        "versions": {"numpy": np.__version__, "pandas": pd.__version__,
                     "sklearn": b2.sklearn.__version__},
        "sample_digest": hashlib.sha256(x.tobytes() + ids.to_numpy().tobytes() + y.tobytes()).hexdigest(),
        "prior_digest": hashlib.sha256((prior / "predictions_oof.csv").read_bytes()).hexdigest(),
        "runner_digest": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    folder = out / "checkpoints"
    folder.mkdir(parents=True, exist_ok=True)
    manifest = out / "experiment_config.json"
    if manifest.exists() and json.loads(manifest.read_text(encoding="utf-8")) != metadata:
        raise ValueError("Checkpoint-Verzeichnis enthält eine andere Konfiguration.")
    manifest.write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8")
    result = ids.copy()
    for j, target in enumerate(b2.TARGETS):
        result[f"actual_{target}"] = y[:, j]

    # A/B werden für die Feature-Importance zusätzlich nachtrainiert.
    order = sorted(range(16), key=lambda m: (m not in (0, 15), m))
    for mask in order:
        if mask in previous and mask not in (0, 15):
            prediction = previous[mask]
        else:
            names = names_for(mask)
            augmented = augment(x, names)
            prediction = np.empty_like(y)
            for train, held in splits:
                engine = int(ids["engine"].iat[held[0]])
                prediction[held] = train_fold(
                    mask, names, augmented, x, y, train, held, engine,
                    cfg["model_params"], previous.get(mask), folder,
                )
        for j, target in enumerate(b2.TARGETS):
            result[f"m{mask:02d}_{target}"] = prediction[:, j]
    save_csv(result, out / "predictions_oof.csv")
    for suffix in ("mdi", "permutation"):
        files = sorted(folder.glob(f"*.{suffix}.csv"))
        save_csv(pd.concat((pd.read_csv(path) for path in files), ignore_index=True),
                 out / f"feature_{suffix}.csv")

    full = pd.DataFrame(augment(x, FEATURES), columns=[*RAW, *FEATURES])
    full["engine"] = ids["engine"]
    relations = []
    parents = (("T24", "T30"), ("T24", "T30"), ("Nc", "T24"), ("Ps30", "P24"))
    for engine, subset in full.groupby("engine"):
        for feature, sensors in zip(FEATURES, parents):
            for sensor in sensors:
                relations.append({
                    "engine": engine, "feature": feature, "sensor": sensor,
                    "spearman": subset[feature].corr(subset[sensor], method="spearman"),
                })
    save_csv(pd.DataFrame(relations), out / "feature_correlations.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for path in ("h5", "source", "prior", "out"):
        parser.add_argument(f"--{path}", required=True, type=Path)
    args = parser.parse_args()
    run(args.h5, args.source, args.prior, args.out)
