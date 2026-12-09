"""Generate strictly grouped cross-fit errors and direct forecasts for Phase 4.2."""
from itertools import combinations
import argparse
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from sklearn.compose import TransformedTargetRegressor
from sklearn.ensemble import RandomForestRegressor
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "b2_failure_mechanisms"))
from common import ENGINES, NC, SENSORS, TRANSFER, crossfit_reference, healthy, load_pool
from forward_feasibility import train_models

CHANNELS = {
    "full14": np.arange(len(SENSORS)),
    "full_noNc": np.flatnonzero(np.arange(len(SENSORS)) != NC),
}


def split(engines, dropped):
    return np.flatnonzero(~np.isin(engines, dropped)), np.flatnonzero(np.isin(engines, dropped))


def pair_data(ids, w, raw, y, dropped):
    engines, cycles = ids.engine.to_numpy(), ids.cycle.to_numpy()
    train, held = split(engines, dropped)
    assert set(engines[held]) == set(dropped) and not np.isin(engines[train], dropped).any()
    train_r, held_r = crossfit_reference(w, raw, engines, cycles, train, held)
    model = train_models(w[train], y[train], train_r)["joint"]
    return train, held, train_r, held_r, model


def healthy_scores(w, ids, train, held):
    cycles, engines = ids.cycle.to_numpy(), ids.engine.to_numpy()
    early = train[cycles[train] <= healthy.EARLY_MAX_CYCLE]
    # The metric depends on W only. The regressor's dummy response conveys no information.
    scaler, knn = healthy.fit_reference(w, w, early)
    distance, threshold, outside = healthy.coverage(w, engines, early, held, scaler, knn)
    return distance / threshold, outside.any(axis=1)


def generate(out):
    ids, w, raw, y = load_pool()
    cfg = json.loads((TRANSFER / "training_config.json").read_text())["archived_settings"]
    assert cfg["split"] == "dev"
    params = cfg["model_params"]
    out.mkdir(parents=True, exist_ok=True)
    for dropped in combinations(map(int, ENGINES), 2):
        t = perf_counter()
        train, held, train_r, held_r, model = pair_data(ids, w, raw, y, dropped)
        ratio, outside = healthy_scores(w, ids, train, held)
        payload = dict(train=train, held=held, healthy_ratio=ratio, healthy_outside=outside,
                       forward_error=model.predict(w[held], y[held]) - held_r)
        for name, channels in CHANNELS.items():
            reg = TransformedTargetRegressor(regressor=RandomForestRegressor(**params),
                                            transformer=StandardScaler())
            reg.fit(np.column_stack((w[train], train_r[:, channels])), y[train])
            payload[name] = reg.predict(np.column_stack((w[held], held_r[:, channels])))
        name = f"pair_{dropped[0]}_{dropped[1]}.npz"
        tmp = out / (name + ".tmp")
        with tmp.open("wb") as stream:
            np.savez_compressed(stream, **payload)
        tmp.replace(out / name)
        print(f"{dropped} · {len(train)} train · {len(held)} predicted · {perf_counter()-t:.1f} s", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE / "inner")
    generate(cli.parse_args().out)
