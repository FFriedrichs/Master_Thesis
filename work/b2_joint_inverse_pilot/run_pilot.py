"""Phase 4.2 on the archived DS05 Development candidate pool."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge

from nested_inputs import CHANNELS, HERE, healthy_scores, pair_data, split
from common import (ENGINES, NC, SENSORS, TRANSFER, cache, difficult, load_pool,
                    crossfit_reference)
from forward_feasibility import train_models
from inverse import (K_LOCAL, MAX_TARGET_DISTANCE, MIN_W_FRACTION, SHRINK,
                     Objective, Support, area, covariance, solution)

BUDGETS = (8, 64)
CAL_ALPHA = 5.
WEIGHTS = ("diag", "shrink")
OFFSET_SEEDS = (42501, 42502, 42503, 42504, 42505, 42506)
LEVELS = (.1, .5)
REFERENCE = {-1: "matched_rows", 8: "S4", 64: "all64"}


def pair_cache(folder, group, units):
    a, b = sorted(group)
    with np.load(folder / f"pair_{a}_{b}.npz", allow_pickle=False) as archive:
        data = {k: archive[k] for k in archive.files}
    for key, index in zip(("train", "held"), split(units, group)):
        np.testing.assert_array_equal(data[key], index)
    return data


def partitions(ids):
    return ids.groupby(["engine", "cycle"], sort=True).indices


def healthy_pick(rows, ratio, outside, budget):
    if budget == 64:
        return rows
    bad = (ratio[rows] > 1.) | outside[rows]
    order = np.lexsort((rows, ratio[rows], bad))
    return np.sort(rows[order[:budget]])


def nested(ids, w, raw, target, train, held, excluded, folder, forward, outer):
    """For outer calibrators, only the other side of a pair archive is read."""
    units, cycles = ids.engine.to_numpy(), ids.cycle.to_numpy()
    errors, models, splits, cal_rows, effect_rows = [], [], [], [], []
    fold = "/".join(map(str, excluded))
    for validation in np.unique(units[train]):
        dropped = (*excluded, int(validation))
        child_tr, child_all = split(units, dropped)
        child_he = child_all[units[child_all] == validation]
        assert np.isin(child_tr, train).all() and np.isin(child_he, train).all()
        assert not np.isin(held, np.r_[child_tr, child_he]).any()
        if len(excluded) == 1:
            inner_archive = pair_cache(folder, dropped, units)
            ii = np.searchsorted(inner_archive["held"], child_he)
            np.testing.assert_array_equal(inner_archive["held"][ii], child_he)
        child_r, child_cv_r = crossfit_reference(w, raw, units, cycles, child_tr, child_he)
        mod = train_models(w[child_tr], target[child_tr], child_r)["joint"]
        models.append(mod)
        child_err = mod.predict(w[child_he], target[child_he]) - child_cv_r
        if len(excluded) == 1:
            np.testing.assert_allclose(child_err, inner_archive["forward_error"][ii], atol=1e-8, rtol=1e-9)
            # Other archive blocks can contain the outer engine. Never include those rows here.
            score = inner_archive["healthy_ratio"][ii]
            outside = inner_archive["healthy_outside"][ii]
            for (_, cy), rows in partitions(ids.iloc[child_he]).items():
                for size in BUDGETS:
                    chosen = healthy_pick(rows, score, outside, size)
                    for name in CHANNELS:
                        p = inner_archive[name][ii[chosen]].mean(axis=0)
                        true = target[child_he[chosen[0]]]
                        cal_rows.append(dict(inner_engine=int(validation), cycle=int(cy), budget=size,
                                             sensor_set=name, pred_eff=p[0], pred_flow=p[1],
                                             actual_eff=true[0], actual_flow=true[1]))
                    effect_rows.append((size, child_err[chosen]))
        errors.append(child_err)
        splits.append(dict(outer_population=fold, inner_held_engine=int(validation),
                           train_engines="|".join(map(str, np.unique(units[child_tr]))),
                           n_train=len(child_tr), n_inner=len(child_he)))
    err = np.concatenate(errors)
    cov = covariance(err, forward.r_scale.scale_)
    design_effect = []
    for weight, matrix in cov.items():
        chol = np.linalg.cholesky(matrix)
        whitener = np.linalg.solve(chol, np.diag(1/forward.r_scale.scale_))
        for size in BUDGETS if outer else ():
            values = np.stack([e @ whitener.T for n, e in effect_rows if n == size])
            point_var = values.reshape(-1, values.shape[-1]).var(axis=0, ddof=1)
            mean_var = values.mean(axis=1).var(axis=0, ddof=1)
            for name, inflate in zip(SENSORS, size * mean_var / point_var):
                design_effect.append(dict(fold=fold, weight=weight, budget=size,
                                          whitened_channel=name, variance_ratio=inflate))
    return models, cov, splits, pd.DataFrame(cal_rows), design_effect


def fit_calibrators(training, fold, model):
    assert set(training.inner_engine) == set(ENGINES) - {fold}
    fits, config, details = {}, [], []
    for key, block in training.groupby(["sensor_set", "budget"], sort=True):
        assert len(block) == 325
        p = block[["pred_eff", "pred_flow"]].to_numpy()
        y = block[["actual_eff", "actual_flow"]].to_numpy()
        scale = model.y_scale
        reg = Ridge(alpha=CAL_ALPHA).fit(scale.transform(p), (y - p)/scale.scale_)
        fits[key] = (reg, scale)
        shift = reg.intercept_ - reg.coef_ @ (scale.mean_/scale.scale_)
        config.append(dict(fold=int(fold), sensor_set=key[0], budget=int(key[1]), n=len(p),
                           alpha=CAL_ALPHA, training_engines=sorted(map(int, block.inner_engine.unique())),
                           native_matrix=(np.eye(2)+scale.scale_[:, None]*reg.coef_/scale.scale_).tolist(),
                           native_intercept=(scale.scale_*shift).tolist()))
        details.append(block.assign(outer_engine=fold))
    return fits, config, details


def calibrated(p, fit):
    reg, scale = fit
    return p + reg.predict(scale.transform(p[None, :]))[0]*scale.scale_


def solution_record(z, status, active, support, a, b, fallback, model, method, seconds, diag):
    finite = z is not None and np.isfinite(z).all()
    if not finite and status == "estimated":
        status = "numerical_failure"
    value = model.y_scale.inverse_transform(z[None])[0] if finite else fallback
    accepted = bool(finite and status == "estimated")
    mean_dist, max_dist = support.density(z) if finite else (np.nan, np.nan)
    output_z = z if accepted else model.y_scale.transform(fallback[None])[0]
    final_mean, final_max = (mean_dist, max_dist) if accepted else support.density(output_z)
    def inside(equations):
        return bool(equations is not None and
                    (equations[:, :2] @ output_z + equations[:, 2] <= 1e-10).all())

    return dict(method=method, pred_eff=output_z[0]*model.y_scale.scale_[0]+model.y_scale.mean_[0],
                pred_flow=output_z[1]*model.y_scale.scale_[1]+model.y_scale.mean_[1],
                attempted_eff=value[0] if finite else np.nan, attempted_flow=value[1] if finite else np.nan,
                status=status, accepted=accepted, active=bool(active and finite), solve_seconds=seconds,
                W_covered_fraction=support.w_fraction, local_region_status=support.status,
                local_area=area(support.local_hull[0]), global_area=area(support.global_hull[0]),
                nearest_train_pair_mean=mean_dist, nearest_train_pair_max=max_dist,
                returned_nearest_train_pair_mean=final_mean, returned_nearest_train_pair_max=final_max,
                returned_in_marginal_box=inside(support.box[1]),
                returned_in_global_hull=inside(support.global_hull[1]),
                returned_in_local_intersection=inside(support.local_hull[1]),
                reconstructed_rms=np.sqrt(np.mean((a @ output_z - b)**2)),
                attempted_reconstructed_rms=np.sqrt(np.mean((a @ z - b)**2)) if finite else np.nan, **diag)


def inverse_records(objective, rows, base, region, model, prior, delta=None, controls=True):
    a, b, diag = objective.flight(rows)
    if delta is not None:
        shift = (delta[rows, None] * objective.whitener[:, np.flatnonzero(objective.channels == NC)[0]])
        b = b + shift.ravel()
    g, v = a.T @ a, a.T @ b
    styles = {"J2": region.box, "J2H": region.global_hull, "J3": region.local_hull}
    if not controls:
        styles = {"J2": region.box, "J3": region.local_hull}
    for name, (vertices, equations) in styles.items():
        t = perf_counter()
        z, active = None, False
        state = "estimated"
        if vertices is None:
            state = region.status
        else:
            z, active = solution(g, v, vertices, equations)
            if name == "J3" and region.density(z)[1] > MAX_TARGET_DISTANCE:
                state = "sparse_target"
        yield solution_record(z, state, active, region, a, b, base, model, name, perf_counter()-t, diag)
    if controls:
        t = perf_counter()
        z = np.linalg.lstsq(a, b, rcond=1e-12)[0]
        yield solution_record(z, "estimated", False, region, a, b, base, model, "Unbounded", perf_counter()-t, diag)
        vertices, equations = region.local_hull
        t = perf_counter()
        if vertices is None:
            z, active, state = None, False, region.status
        else:
            z, active = solution(np.eye(2), prior, vertices, equations)
            state = "sparse_target" if region.density(z)[1] > MAX_TARGET_DISTANCE else "estimated"
        yield solution_record(z, state, active, region, a, b, base, model, "SupportPrior", perf_counter()-t, diag)


def direct_record(name, p, elapsed=0.):
    return dict(method=name, weight="none", pred_eff=p[0], pred_flow=p[1], status="direct",
                accepted=True, active=False, solve_seconds=elapsed)


def archived_choices(ids):
    banks = pd.read_csv(TRANSFER / "flight_point_selections.csv", usecols=[
        "sensor_set", "method", "selection_seed", "budget", "engine", "cycle", "selected_h5_rows"])
    banks = banks.query("sensor_set == 'full14' and method == 'S4' and budget == 8 and selection_seed == 0")
    assert len(banks) == 390
    lookup = pd.Series(np.arange(len(ids)), index=ids.h5_row)
    return {(r.engine, r.cycle): lookup.loc[list(map(int, r.selected_h5_rows.split()))].to_numpy()
            for r in banks.itertuples()}


def offset_map(raw_nc, cycles, e):
    """Replay the archived second RNG draw, which is constant within each flight."""
    code, levels = pd.factorize(cycles, sort=True)
    by_scenario = {("clean", 0): np.zeros(len(cycles))}
    for seed in OFFSET_SEEDS:
        rng = np.random.default_rng(seed + int(e)*100000)
        rng.standard_normal(len(cycles))
        shared = rng.standard_normal(len(levels))[code]
        for per in LEVELS:
            by_scenario[f"Nc_offset_{per:g}", seed] = raw_nc*(1 + per/100*shared) - raw_nc
    return by_scenario


def land_record(flight, objective, rows, region, model, records):
    a, b, _ = objective.flight(rows)
    return dict(flight=list(map(int, flight)), a=a.tolist(), b=b.tolist(),
                y_mean=model.y_scale.mean_.tolist(), y_scale=model.y_scale.scale_.tolist(),
                box=region.box[0].tolist(), global_hull=region.global_hull[0].tolist(),
                local_hull=None if region.local_hull[0] is None else region.local_hull[0].tolist(),
                estimates={p["method"]: [p["pred_eff"], p["pred_flow"]]
                           for p in records if p["method"] in ("J0", "J1", "J2", "J3")},
                region_status=region.status)


def main(out, folder):
    out.mkdir(parents=True, exist_ok=True)
    ids, w, raw, target = load_pool()
    units, cyc = ids.engine.to_numpy(), ids.cycle.to_numpy()
    choices = archived_choices(ids)
    difficult_pairs, matched = difficult(ids)
    by_contrast = {k: x for k, x in matched.groupby("contrast_id")}
    archived_scenarios = pd.read_csv(TRANSFER / "prediction_scenarios.csv")
    scenarios = archived_scenarios.set_index(["sensor_set", "disturbance", "noise_seed"]).scenario_id
    predictions, contrasts, diagproof, calibrations, cal_train, effects, landscapes = [], [], [], [], [], [], []
    timings, weight_cfg = [], []
    for e in ENGINES:
        begin = perf_counter()
        ref = cache(e, "reference")
        direct = cache(e, "predictions")
        train, held = ref["train"], ref["held"]
        np.testing.assert_array_equal(direct["held"], held)
        expected_train, expected_held = split(units, (e,))
        np.testing.assert_array_equal(train, expected_train)
        np.testing.assert_array_equal(held, expected_held)
        model = train_models(w[train], target[train], ref["train_r"])["joint"]
        inner, cov, proof, ca, variance = nested(ids, w, raw, target, train, held, (e,), folder, model, True)
        diagproof.extend(proof)
        effects.extend(variance)
        cal, cfg, cal_source = fit_calibrators(ca, e, model)
        calibrations.extend(cfg)
        cal_train.extend(cal_source)
        support = Support(model, w[train], target[train], units[train], cyc[train])
        good, cloud = support.neighborhoods(model, w[held])
        weight_cfg.append(dict(fold=int(e), W_threshold=support.threshold,
                               residual_scale=model.r_scale.scale_.tolist(),
                               health_mean=model.y_scale.mean_.tolist(), health_sd=model.y_scale.scale_.tolist(),
                               covariances={k: v.tolist() for k, v in cov.items()}))
        maps = offset_map(raw[held, NC], cyc[held], e)
        obj = {(sensor, k): Objective(model, inner, w[held], ref["held_r"], channels, cv)
               for sensor, channels in CHANNELS.items() for k, cv in cov.items()}
        selected = {}
        for flight, all_rows in partitions(ids.iloc[held]).items():
            for n in BUDGETS:
                rows = all_rows if n == 64 else np.searchsorted(held, choices[flight])
                assert len(rows) == n and np.isin(rows, all_rows).all()
                selected[flight, n] = rows
                region = support.region(rows, good, cloud)
                for sensor in CHANNELS:
                    stresses = maps.items() if sensor == "full14" else [(("clean", 0), None)]
                    for (disturbance, seed), delta in stresses:
                        index = scenarios.loc[sensor, disturbance, seed]
                        start = perf_counter()
                        p = direct["predictions"][index, rows].mean(axis=0)
                        values = [direct_record("J0" if n == 64 else "J1", p, perf_counter()-start)]
                        start = perf_counter()
                        q = calibrated(p, cal[sensor, n])
                        values.append(direct_record("J4", q, perf_counter()-start))
                        for k in WEIGHTS:
                            values.extend(dict(weight=k, **r) for r in inverse_records(
                                obj[sensor, k], rows, p, region, model, support.prior, delta,
                                controls=disturbance == "clean"))
                        record = dict(engine=flight[0], cycle=flight[1], budget=n, selection=REFERENCE[n],
                                      sensor_set=sensor, disturbance=disturbance, seed=seed,
                                      healthy_bad_fraction=np.mean((ref["healthy_distance"][rows] >
                                          ref["healthy_threshold"][rows]) | ref["healthy_outside"][rows]),
                                      h5_rows=" ".join(map(str, ids.h5_row.iloc[held[rows]])))
                        predictions.extend(dict(**record, **p) for p in values)
                        if (disturbance, sensor, n) == ("clean", "full14", 8):
                            # Three fixed cycle ranks per engine. Later plot a prespecified subset of engines.
                            rank = ((all_rows[0]) // 64)
                            if rank in (0, 32, 64):
                                vals = [p for p in values if p["weight"] in ("none", "shrink")]
                                landscapes.append(land_record(flight, obj["full14", "shrink"], rows, region, model, vals))
        for row in difficult_pairs.itertuples():
            for side in ("a", "b"):
                if getattr(row, f"engine_{side}") != e:
                    continue
                links = by_contrast[row.contrast_id]
                for matching_side, frame in links.groupby("held_fold_side"):
                    rows = np.searchsorted(held, frame[f"idx_{side}"].to_numpy())
                    assert np.array_equal(held[rows], frame[f"idx_{side}"].to_numpy())
                    contrasts.extend(on_matched(row.contrast_id, side, matching_side, rows, held,
                                                region_for=support.region(rows, good, cloud), model=model,
                                                objective=obj, base=lambda sensor: direct["predictions"][
                                                    scenarios.loc[sensor, "clean", 0], rows].mean(axis=0),
                                                prior=support.prior, population="separate_LOEO",
                                                calibrators=cal, ids=ids))
        timings.append(dict(population=str(e), context="outer", elapsed_seconds=perf_counter()-begin))
        print(f"Outer {e} · {perf_counter()-begin:.1f} s", flush=True)

    result = pd.DataFrame(predictions)
    group_result, group_proof, group_times = common_pair_controls(ids, w, raw, target, folder, difficult_pairs,
                                                                  by_contrast)
    contrasts.extend(group_result)
    diagproof.extend(group_proof)
    timings.extend(group_times)
    result.to_csv(out / "prediction_stage.csv", index=False)
    pd.DataFrame(contrasts).to_csv(out / "matched_and_common_predictions.csv", index=False)
    pd.concat(cal_train).to_csv(out / "calibration_inner_oof.csv", index=False)
    pd.DataFrame(diagproof).to_csv(out / "nested_split_audit.csv", index=False)
    pd.DataFrame(effects).to_csv(out / "within_flight_variance.csv", index=False)
    pd.DataFrame(timings).to_csv(out / "run_times.csv", index=False)
    (out / "objective_landscape_data.json").write_text(json.dumps(landscapes), encoding="utf-8")
    (out / "pilot_config.json").write_text(json.dumps(dict(budgets=BUDGETS, calibration_alpha=CAL_ALPHA,
        covariance_shrinkage=SHRINK, local_neighbors=K_LOCAL, W_coverage_min=MIN_W_FRACTION,
        maximum_local_target_pair_distance=MAX_TARGET_DISTANCE, offset_seeds=OFFSET_SEEDS,
        offset_levels_pct=LEVELS, weight_cfg=weight_cfg, calibration=calibrations), indent=2), encoding="utf-8")


def on_matched(contrast_id, side, matching_side, rows, held, region_for, model, objective, base,
               prior, population, calibrators, ids):
    output = []
    for sensor in CHANNELS:
        p = base(sensor)
        values = [direct_record("R_matched", p)]
        if calibrators is not None:
            values.append(direct_record("J4", calibrated(p, calibrators[sensor, 64])))
        for k in WEIGHTS:
            values.extend(dict(weight=k, **r) for r in inverse_records(
                objective[sensor, k], rows, p, region_for, model, prior, controls=False))
        fields = dict(contrast_id=int(contrast_id), endpoint=side, matching_fold_side=matching_side,
                      data_kind="historical_W_rows", population=population, sensor_set=sensor,
                      budget=-1, n_rows=len(rows), h5_rows=" ".join(map(str, ids.h5_row.iloc[held[rows]])))
        output.extend(dict(**fields, **p) for p in values)
    return output


def common_pair_controls(ids, w, raw, target, folder, pairs, by_contrast):
    results, proofs, timings = [], [], []
    units, cycles = ids.engine.to_numpy(), ids.cycle.to_numpy()
    for group, part in pairs.groupby(["engine_a", "engine_b"], sort=True):
        start = perf_counter()
        group = tuple(map(int, group))
        train, held, _, held_r, model = pair_data(ids, w, raw, target, group)
        archive = pair_cache(folder, group, units)
        np.testing.assert_array_equal(archive["held"], held)
        children, cov, audit, _, _ = nested(ids, w, raw, target, train, held, group, folder, model, False)
        proofs.extend(audit)
        support = Support(model, w[train], target[train], units[train], cycles[train])
        good, cloud = support.neighborhoods(model, w[held])
        obj = {(sensor, k): Objective(model, children, w[held], held_r, channels, c)
               for sensor, channels in CHANNELS.items() for k, c in cov.items()}
        flights = partitions(ids.iloc[held])
        selection = {}
        for row in part.itertuples():
            links = by_contrast[row.contrast_id]
            for side in ("a", "b"):
                for mside, frame in links.groupby("held_fold_side"):
                    rows = np.searchsorted(held, frame[f"idx_{side}"].to_numpy())
                    assert np.array_equal(held[rows], frame[f"idx_{side}"].to_numpy())
                    results.extend(on_matched(row.contrast_id, side, mside, rows, held,
                                              region_for=support.region(rows, good, cloud), model=model,
                                              objective=obj, base=lambda sensor: archive[sensor][rows].mean(axis=0),
                                              prior=support.prior, population="common_leave_two",
                                              calibrators=None, ids=ids))
                flight = tuple(getattr(row, f"{key}_{side}") for key in ("engine", "cycle"))
                for n in BUDGETS:
                    key = (flight, n)
                    if key not in selection:
                        rows = healthy_pick(flights[flight], archive["healthy_ratio"], archive["healthy_outside"], n)
                        region = support.region(rows, good, cloud)
                        all_values = []
                        for sensor in CHANNELS:
                            p = archive[sensor][rows].mean(axis=0)
                            values = [direct_record("J0" if n == 64 else "J1", p)]
                            for k in WEIGHTS:
                                values.extend(dict(weight=k, **r) for r in inverse_records(
                                    obj[sensor, k], rows, p, region, model, support.prior, controls=False))
                            all_values.extend(dict(sensor_set=sensor, **v) for v in values)
                        selection[key] = rows, all_values
                    rows, values = selection[key]
                    fields = dict(contrast_id=int(row.contrast_id), endpoint=side, matching_fold_side="none",
                                  data_kind="selected_flight", population="common_leave_two",
                                  budget=n, n_rows=len(rows), h5_rows=" ".join(map(str, ids.h5_row.iloc[held[rows]])))
                    results.extend(dict(**fields, **p) for p in values)
        timing = perf_counter()-start
        timings.append(dict(population="/".join(map(str, group)), context="common_leave_two", elapsed_seconds=timing))
        print(f"Common {group} · {timing:.1f} s", flush=True)
    return results, proofs, timings


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE)
    cli.add_argument("--inner", type=Path, default=HERE / "inner")
    args = cli.parse_args()
    main(args.out, args.inner)
