"""Vergleicht Rohsensoren und vier abgeleitete DS05-Features auf den B2-Folds."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import train_b2_ds05 as b2

FEATURES = ("T30/T24", "T30−T24", "Nc korrigiert", "Ps30/P24")
VARIANTS = {"A Rohsensoren": (), "B Alle vier": FEATURES}
VARIANTS.update({f"C {feature}": (feature,) for feature in FEATURES})
TEMP_REF_K = 288.15
UNIT_SOURCE = "https://doi.org/10.3390/data6010005"
REF_SOURCE = "https://ntrs.nasa.gov/api/citations/19770009539/downloads/19770009539.pdf"


def feature_columns(x):
    raw = {name: x[:, i] for i, name in enumerate((*b2.W, *b2.SENSORS))}
    t24, t30 = raw["T24"] / 1.8, raw["T30"] / 1.8
    if np.any((t24 <= 0) | (t30 <= 0) | (raw["P24"] <= 0)
              | (raw["Ps30"] <= 0) | (raw["Nc"] <= 0)):
        raise ValueError("Temperaturen, Drücke und Nc müssen positiv sein.")
    return dict(zip(FEATURES, (
        t30 / t24, t30 - t24, raw["Nc"] / np.sqrt(t24 / TEMP_REF_K),
        raw["Ps30"] / raw["P24"],
    )))


def verify_baseline(config, saved, identity, y, strata, sample_path, source):
    expected = {
        "split": "dev", "splitter": "LeaveOneGroupOut",
        "model": "RandomForestRegressor",
        "features": [*b2.W, *b2.SENSORS], "targets": list(b2.TARGETS),
        "target_zero_based_columns": [4, 5],
    }
    if (any(config.get(k) != v for k, v in expected.items())
            or config["dataset_bytes"] != sample_path.stat().st_size
            or any(config["model_params"].get(k) != v for k, v in b2.FOREST.items())):
        raise ValueError("Die gespeicherte A-Konfiguration passt nicht zum Experiment.")
    pd.testing.assert_frame_equal(saved[identity.columns], identity, check_dtype=False)
    pd.testing.assert_frame_equal(
        pd.read_csv(source / "sampling_cycles.csv"), strata, check_dtype=False
    )
    np.testing.assert_array_equal(saved[[f"actual_{t}" for t in b2.TARGETS]], y)
    if not np.isfinite(saved[[f"pred_{t}" for t in b2.TARGETS]]).all().all():
        raise ValueError("Unvollständige A-Vorhersagen.")


def prediction_col(variant, target):
    return f"{variant} | {target}"


def run(h5, source, out):
    config = json.loads((source / "config.json").read_text(encoding="utf-8"))
    saved = pd.read_csv(source / "predictions_oof.csv", float_precision="round_trip")
    x, y, identity, strata = b2.load_sample(h5)
    verify_baseline(config, saved, identity, y, strata, h5, source)
    units = identity["engine"].to_numpy()
    folds = [
        {
            "held_out_engine": int(units[held][0]),
            "train_engines": np.unique(units[train]).tolist(),
            "n_train": len(train), "n_evaluated": len(held),
        }
        for train, held in b2.LeaveOneGroupOut().split(identity, groups=units)
    ]
    if folds != config["folds"]:
        raise ValueError("Die Engine-Folds stimmen nicht mit A überein.")

    features = feature_columns(x)
    oof = identity.copy()
    for target in b2.TARGETS:
        oof[f"actual_{target}"] = saved[f"actual_{target}"]
        oof[prediction_col("A Rohsensoren", target)] = saved[f"pred_{target}"]

    for variant, names in VARIANTS.items():
        if not names:
            continue
        print(variant, flush=True)
        augmented = np.column_stack([x, *(features[name] for name in names)])
        prediction = identity.copy()
        _, variant_folds = b2.evaluate(augmented, y, prediction, config["model_params"]["n_jobs"])
        if variant_folds != config["folds"]:
            raise ValueError(f"Abweichender Fold in {variant}.")
        for target in b2.TARGETS:
            oof[prediction_col(variant, target)] = prediction[f"pred_{target}"]

    out.mkdir(parents=True, exist_ok=True)
    oof.to_csv(out / "predictions_oof.csv", index=False)
    metadata = {
        "dataset": str(h5.resolve()),
        "baseline": config,
        "variants": VARIANTS,
        "raw_units": {"T24": "deg R", "T30": "deg R", "Nc": "rpm",
                      "P24": "psia", "Ps30": "psia"},
        "kelvin_per_rankine": 1 / 1.8,
        "temperature_reference_K": TEMP_REF_K,
        "temperature_reference_deg_R": TEMP_REF_K * 1.8,
        "feature_units": {"T30/T24": "1", "T30−T24": "K",
                          "Nc korrigiert": "rpm", "Ps30/P24": "1"},
        "unit_source": UNIT_SOURCE,
        "reference_source": REF_SOURCE,
    }
    (out / "experiment_config.json").write_text(
        json.dumps(metadata, indent=2, ensure_ascii=False), encoding="utf-8"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.h5, args.source, args.out)
