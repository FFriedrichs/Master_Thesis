"""Verify the exact baseline again with training-fold instrumentation."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import train_b2_ds05 as b2

base = Path("/workspace/work")
source = base / "b2_results"
config = json.loads((source / "config.json").read_text())
x, y, metadata, _ = b2.load_sample(base / "N-CMAPSS_DS05.h5")
original = pd.read_csv(source / "predictions_oof.csv", float_precision="round_trip")
np.testing.assert_array_equal(metadata, original[metadata.columns])
np.testing.assert_array_equal(y, original[[f"actual_{target}" for target in b2.TARGETS]])
units = metadata["engine"].to_numpy()
passed = []

class AuditedScaler(b2.StandardScaler):
    def fit(self, X, y=None, sample_weight=None):
        engine = b2.ENGINES[len(passed)]
        train = units != engine
        np.testing.assert_array_equal(X, targets[train])
        result = super().fit(X, y, sample_weight=sample_weight)
        np.testing.assert_allclose(self.mean_, targets[train].mean(axis=0), atol=1e-15)
        if self.n_samples_seen_ != int(train.sum()):
            raise RuntimeError("StandardScaler sample count is incorrect.")
        return result

class AuditedForest(b2.RandomForestRegressor):
    def fit(self, X, y, sample_weight=None):
        engine = b2.ENGINES[len(passed)]
        train = units != engine
        nt = targets[train]
        np.testing.assert_array_equal(X, features[train])
        np.testing.assert_allclose(y, (nt - nt.mean(axis=0)) / nt.std(axis=0), atol=1e-12)
        result = super().fit(X, y, sample_weight=sample_weight)
        passed.append({"held_out_engine": engine, "fit_rows": len(X),
                       "target_scaler_train_only": True, "forest_train_only": True})
        return result

targets, features = y, x
b2.StandardScaler = AuditedScaler
b2.RandomForestRegressor = AuditedForest
_, folds = b2.evaluate(x, y, metadata, config["model_params"]["n_jobs"])
assert folds == config["folds"]
new = metadata[[f"pred_{target}" for target in b2.TARGETS]].to_numpy()
old = original[[f"pred_{target}" for target in b2.TARGETS]].to_numpy()
np.testing.assert_allclose(new, old, rtol=0, atol=1e-13)
summary = {"folds": passed, "max_absolute_prediction_difference": float(np.abs(new - old).max())}
print(summary)
(base / "b2_replay_verified.json").write_text(json.dumps(summary, indent=2))
