"""Reproduce the fixed R baselines and construct paired observed sensor arrays."""
import argparse
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
import pandas as pd
from sklearn.compose import TransformedTargetRegressor
from sklearn.ensemble import RandomForestRegressor
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
PHASE42 = WORK / "b2_joint_inverse_pilot"
sys.path.insert(0, str(PHASE42))
from nested_inputs import CHANNELS
from common import ENGINES, NC, SENSORS, TRANSFER, cache, healthy, load_pool

LEVELS = (.01, .05, .1, .25, .5)
SEEDS = (42501, 42502, 42503, 42504, 42505, 42506)
SCENARIOS = [(0., 0), *((n, s) for n in LEVELS for s in SEEDS)]


def offset_truth(ids):
    cycles, engine = ids.cycle, int(ids.engine.iat[0])
    codes, levels = pd.factorize(cycles, sort=True)
    by_seed = {}
    for seed in SEEDS:
        rng = np.random.default_rng(seed + engine*100000)
        rng.standard_normal(len(cycles))  # Archive order: independent per-row draw first.
        by_seed[seed] = rng.standard_normal(len(levels))[codes]
    return np.stack([np.zeros(len(cycles)) if seed == 0 else level/100*by_seed[seed]
                     for level, seed in SCENARIOS])


def prepare(out):
    ids, w, raw, y = load_pool()
    cfg = json.loads((TRANSFER / "training_config.json").read_text())["archived_settings"]
    scenarios = pd.read_csv(TRANSFER / "prediction_scenarios.csv").set_index(
        ["sensor_set", "disturbance", "noise_seed"]).scenario_id
    assert cfg["split"] == "dev"
    out.mkdir(parents=True, exist_ok=True)
    for e in ENGINES:
        begin = perf_counter()
        ref = cache(e, "reference")
        pred_archive = cache(e, "predictions")
        train, held = ref["train"], ref["held"]
        units = ids.engine.to_numpy()
        np.testing.assert_array_equal(train, np.flatnonzero(units != e))
        np.testing.assert_array_equal(held, np.flatnonzero(units == e))
        np.testing.assert_array_equal(held, pred_archive["held"])
        train_early = train[ids.cycle.to_numpy()[train] <= healthy.EARLY_MAX_CYCLE]
        scaler, knn = healthy.fit_reference(w, raw, train_early)
        healthy_eval = knn.predict(scaler.transform(w[held]))
        np.testing.assert_allclose(raw[held] - healthy_eval, ref["held_r"], atol=1e-10, rtol=0.)
        offsets = offset_truth(ids.iloc[held])
        observed = np.broadcast_to(raw[held], (len(SCENARIOS), len(held), len(SENSORS))).copy()
        observed[:, :, NC] *= 1 + offsets
        residual = observed - healthy_eval[None, :, :]
        reg = TransformedTargetRegressor(regressor=RandomForestRegressor(**cfg["model_params"]),
                                        transformer=StandardScaler())
        reg.fit(np.column_stack((w[train], ref["train_r"])), y[train])
        full = []
        largest = 0.
        for r, (level, seed) in zip(residual, SCENARIOS):
            pred = reg.predict(np.column_stack((w[held], r)))
            if level in (0., .1, .5):
                disturbance = "clean" if level == 0. else f"Nc_offset_{level:g}"
                previous = pred_archive["predictions"][scenarios.loc["full14", disturbance, seed]]
                largest = max(largest, float(np.max(np.abs(pred - previous))))
                np.testing.assert_allclose(pred, previous, atol=1e-12, rtol=0.)
            full.append(pred)
        no_nc = pred_archive["predictions"][scenarios.loc["full_noNc", "clean", 0]]
        dest = out / f"fold_{e}.npz"
        with dest.with_suffix(".tmp").open("wb") as stream:
            np.savez_compressed(stream, held=held, observed_residual=residual, healthy=healthy_eval,
                                baseline=np.stack(full), baseline_without_nc=no_nc,
                                true_offset=offsets, max_archived_R_difference=largest)
        dest.with_suffix(".tmp").replace(dest)
        print(f"Engine {e} · {perf_counter()-begin:.1f} s · archive difference {largest:.3g}", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE / "run_data")
    prepare(cli.parse_args().out)
