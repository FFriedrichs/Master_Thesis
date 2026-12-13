"""Run independent Nc calibration against locked historical DS05 LOEO baselines."""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from sklearn.compose import TransformedTargetRegressor
from sklearn.ensemble import RandomForestRegressor
from sklearn.preprocessing import StandardScaler

from calibration import (HERE, WORK, calibrated, check_profile, effective, local_curves, verify_math)
from models import (ARCHIVE, ENGINES, FULL, NC, WITHOUT, Conditional, Development, OFFSET_SCALE,
                    PHASE51, Profile, crossfit_reference, native_design, offset_truth, working_arrays,
                    SCENARIOS)
from inverse import Support
from profile_inverse import MAX_BETA

HASH = 'bbf1af3e70c55a427d7cec902432a6136a5c2c9d4077dcb113131502cab4fd69'
PROTOCOL = json.loads((HERE / 'protocol.json').read_text())
CAL = PROTOCOL['calibration']
SDS = tuple(CAL['sd_pct'])
FULL_SCENARIOS = np.arange(len(SCENARIOS))
STRESS_SCENARIOS = np.array([i for i, (level, _) in enumerate(SCENARIOS) if level in CAL['stress_gain_sd_pct']])
GZIP = {'method': 'gzip', 'mtime': 0}


def forest_regressor(data, fit, channels, train_residual):
    params = json.loads((WORK / 'b2_ds05_multipoint_transfer' / 'training_config.json').read_text())
    forest = TransformedTargetRegressor(
        regressor=RandomForestRegressor(**params['archived_settings']['model_params']),
        transformer=StandardScaler())
    forest.fit(np.column_stack((data.w[fit.train], train_residual[:, channels])), data.y[fit.train])
    return forest


def simulate_instruments(data, fit, engine, archive):
    gains = offset_truth(data.ids.iloc[fit.held])
    measured = fit.residual.copy()
    measured = np.broadcast_to(measured, (len(SCENARIOS), *measured.shape)).copy()
    measured[:, :, NC] += gains * data.raw[fit.held, NC]
    absolute_nc = measured[:, :, NC] + fit.reference[:, NC]
    cycles = data.cycles[fit.held]
    flights, cycle_inverse = np.unique(cycles, return_inverse=True)
    by_seed = {}
    for _, seed in SCENARIOS:
        if seed not in by_seed:
            by_seed[seed] = np.array([np.random.default_rng(np.random.SeedSequence(
                [CAL['seed_namespace'], int(engine), int(cycle), seed])).standard_normal() for cycle in flights])
    standard = np.stack([by_seed[s][cycle_inverse] for _, s in SCENARIOS])
    deltas = {}
    for sd, bias in [(s, 0.) for s in SDS] + [(s, b) for s in CAL['stress_sd_pct'] for b in CAL['stress_bias_pct']]:
        scenarios = FULL_SCENARIOS if bias == 0. else STRESS_SCENARIOS
        observation = gains[scenarios] + (sd * standard[scenarios] + bias) / 100
        assert np.all(1 + observation > 0)
        deltas[sd, bias] = (scenarios, observation)

    tr, _ = crossfit_reference(data.w, data.raw, data.units, data.cycles, fit.train, fit.held)
    forest = forest_regressor(data, fit, FULL, tr)
    seed_archive = archive / f'fold_{engine}.npz'
    if seed_archive.exists():
        with np.load(seed_archive, allow_pickle=False) as x:
            np.testing.assert_array_equal(x['held'], fit.held)
            np.testing.assert_allclose(x['observed_residual'], measured, atol=1e-9, rtol=0.)
            np.testing.assert_array_equal(x['true_offset'], gains)
            baseline, reduced = x['baseline'], x['baseline_without_nc']
        sample = np.column_stack((data.w[fit.held], measured[0]))
        np.testing.assert_allclose(forest.predict(sample), baseline[0], atol=1e-12, rtol=0.)
    else:
        baseline = np.stack([forest.predict(np.column_stack((data.w[fit.held], x))) for x in measured])
        reduced = forest_regressor(data, fit, WITHOUT, tr).predict(
            np.column_stack((data.w[fit.held], measured[0][:, WITHOUT])))

    print(f'Engine {engine}: Random Forest und Kalibrierung vorbereitet', flush=True)
    corrected_predictions = {}
    for (sd, bias), (scenarios, observed) in deltas.items():
        fixed = measured[scenarios].copy()
        fixed[:, :, NC] = absolute_nc[scenarios] / (1 + observed) - fit.reference[:, NC]
        features = np.concatenate((np.broadcast_to(data.w[fit.held], (*fixed.shape[:2], 4)), fixed), axis=2)
        corrected_predictions[sd, bias] = forest.predict(features.reshape(-1, features.shape[-1])).reshape(len(scenarios), len(cycles), 2)
    return measured, gains, deltas, baseline, reduced, corrected_predictions


def support_record(region, rows, good_w, clouds, z, health_sd, lo, hi):
    minimum = np.abs(z - z.clip(lo, hi)) * health_sd * 100
    is_global = bool(np.all(region.global_hull[1][:, :2] @ z + region.global_hull[1][:, 2] <= 1e-10))
    n_local = 0
    for row in rows[good_w[rows]]:
        _, equation = clouds[row]
        n_local += equation is not None and np.all(equation[:, :2] @ z + equation[:, 2] <= 1e-10)
    return dict(outside_eff_box=bool(minimum[0] > 1e-10), outside_flow_box=bool(minimum[1] > 1e-10),
                minimum_eff_error_pp=minimum[0], minimum_flow_error_pp=minimum[1],
                inside_global_joint=is_global, local_truth_support_fraction=n_local / len(rows),
                local_W_support_fraction=good_w[rows].mean())


def record(tables, meta, method, covariance, prediction, beta, scenarios, observation,
           cal_sd=np.nan, bias=0., is_box=None):
    if is_box is None:
        is_box = np.full((len(prediction), 2), np.nan)
    for k, i in enumerate(scenarios):
        level, seed = SCENARIOS[i]
        tables['predictions'].append(dict(**meta, method=method, covariance=covariance,
            gain_sd_pct=level, gain_seed=seed, cal_sd_pct=cal_sd, cal_bias_pct=bias,
            pred_eff=prediction[k, 0], pred_flow=prediction[k, 1], estimated_gain=beta[k] * OFFSET_SCALE,
            cal_observation=observation[k], bound_eff=is_box[k, 0], bound_flow=is_box[k, 1],
            gain_bound=abs(beta[k]) >= MAX_BETA - 1e-7 if covariance != 'none' and np.isfinite(beta[k]) else np.nan))


def box_flags(z, lo, hi):
    return (np.abs(z - lo) < 1e-7) | (np.abs(z - hi) < 1e-7)


def retrospective(profile, pos, zs, targets, gain, z, scales, sd, observation, limit):
    actual_beta = gain / OFFSET_SCALE
    derivative = profile.a + actual_beta * profile.d
    v = profile.g + profile.d @ zs
    err = profile.x[pos] - (derivative @ zs + actual_beta * profile.g)
    _, k, kc, _ = effective(derivative, v, sd / OFFSET_SCALE)
    health_sensor = 100 * scales * (k @ err)
    health_cal = 100 * scales * kc * (observation - gain) / OFFSET_SCALE
    health_empirical = 100 * (z - targets)
    return dict(sensor_flow_pp=health_sensor[1], cal_flow_pp=health_cal[1],
                linear_flow_pp=(health_sensor + health_cal)[1], actual_flow_error_pp=health_empirical[1],
                limit_active=limit)


def fold(data, engine, out, archived_forest):
    begin = perf_counter()
    tables = defaultdict(list)
    fit = data.fit((engine,))
    train_rows, errors = data.oof((engine,))
    assert np.array_equal(train_rows, fit.train) and np.all(data.units[fit.held] == engine)
    health = fit.model.y_scale
    scale, centre = health.scale_, health.mean_
    bounds = health.transform(data.y[fit.train])
    lo, hi = bounds.min(axis=0), bounds.max(axis=0)
    w = data.w[fit.held]
    calibration = Conditional(data.w[train_rows], errors, data.units[train_rows], fit.model.r_scale.scale_)
    regime, _ = calibration.regime(w)
    base, slopes = native_design(fit, w)
    region = Support(fit.model, data.w[fit.train], data.y[fit.train],
                     data.units[fit.train], data.cycles[fit.train])
    good_w, clouds = region.neighborhoods(fit.model, w)
    measured, gain, obs, baseline, reduced, corrected = simulate_instruments(data, fit, engine, archived_forest)
    centered = measured - base[None]
    matrices = {}
    for name in ('A', 'B'):
        white = calibration.whiteners(name, FULL)[regime]
        matrices[name] = (*working_arrays(slopes, fit.reference[:, NC] + base[:, NC], white, FULL),
                          np.einsum('rij,krj->kri', white, centered))
    hist_variance = pd.read_csv(WORK / 'b2_joint_inverse_pilot' / 'within_flight_variance.csv')
    hist_variance = hist_variance.query('fold == @engine and weight == "shrink"').groupby('budget').variance_ratio.median()
    tables['fold_configuration'].append(dict(engine=int(engine), train_engines='|'.join(
        map(str, np.unique(data.units[fit.train]))), n_train=len(fit.train), n_held=len(fit.held),
        fold_scale_eff=scale[0], fold_scale_flow=scale[1], lo_eff=lo[0]*scale[0]+centre[0],
        hi_eff=hi[0]*scale[0]+centre[0], lo_flow=lo[1]*scale[1]+centre[1],
        hi_flow=hi[1]*scale[1]+centre[1]))

    for flight_i, (key, all_indices) in enumerate(data.all64.items()):
        if key[0] != engine:
            continue
        target = data.y[all_indices[0]]
        truth_z = health.transform(target[None])[0]
        assert np.all(data.y[all_indices] == target)
        for size in PROTOCOL['historical_design']['budgets']:
            indices = data.s4[key] if size == 8 else all_indices
            rows = np.searchsorted(fit.held, indices)
            np.testing.assert_array_equal(fit.held[rows], indices)
            assert np.all(gain[:, rows] == gain[:, rows[:1]])
            meta = dict(engine=int(engine), cycle=int(key[1]), budget=size)
            truths = dict(**meta, true_eff=target[0], true_flow=target[1])
            tables['support'].append(dict(**truths, **support_record(region, rows, good_w, clouds, truth_z, scale, lo, hi)))
            true_gain = gain[:, rows[0]]
            for j, (level, seed) in enumerate(SCENARIOS):
                tables['gain_truth'].append(dict(**meta, gain_sd_pct=level, gain_seed=seed, true_gain=true_gain[j]))
            nan = np.full(len(SCENARIOS), np.nan)
            record(tables, meta, 'R', 'none', baseline[:, rows].mean(axis=1), nan, FULL_SCENARIOS, nan)
            rnc = np.broadcast_to(reduced[rows].mean(axis=0), (len(SCENARIOS), 2))
            record(tables, meta, 'R_noNc', 'none', rnc, nan, FULL_SCENARIOS, nan)
            for (cal_sd, bias), (scenarios, observation) in obs.items():
                sample = observation[:, rows[0]]
                assert np.all(observation[:, rows] == sample[:, None])
                rcal = corrected[cal_sd, bias][:, rows].mean(axis=1)
                record(tables, meta, 'R_cal', 'none', rcal, sample / OFFSET_SCALE,
                       scenarios, sample, cal_sd, bias)
            for name, (aa, gg, dd, xx) in matrices.items():
                a, g, d = aa[rows].reshape(-1, 2), gg[rows].ravel(), dd[rows].reshape(-1, 2)
                x = xx[:, rows].reshape(len(SCENARIOS), -1)
                profile = Profile(a, g, d, x, lo, hi)
                tables['information_by_flight'].extend(dict(**meta, covariance=name, **info)
                    for info in local_curves(a, g, SDS, scale))
                zero = np.zeros(len(SCENARIOS))
                known = profile.at(true_gain / OFFSET_SCALE, 0.)[0]
                free_z, free_beta = profile.exact(0.)
                shrink_z, shrink_beta = profile.exact(hist_variance[size])
                for method, z, beta in (('J2_zero', profile.known(), zero),
                        ('J2_oracle', known, true_gain / OFFSET_SCALE),
                        ('J2_free', free_z, free_beta), ('J2_shrink', shrink_z, shrink_beta)):
                    record(tables, meta, method, name, centre + z * scale, beta, FULL_SCENARIOS, nan,
                           is_box=box_flags(z, lo, hi))
                for (cal_sd, bias), (scenarios, observation) in obs.items():
                    sample = observation[:, rows[0]]
                    p = profile if bias == 0 else Profile(a, g, d, x[scenarios], lo, hi)
                    z, beta = calibrated(p, sample, cal_sd / 100)
                    pred = centre + z * scale
                    flags = box_flags(z, lo, hi)
                    record(tables, meta, 'J2_cal', name, pred, beta, scenarios, sample, cal_sd, bias, flags)
                    if flight_i % 65 == 8 and bias == 0 and cal_sd in (.005, .5):
                        gap = check_profile(p, z[-1], beta[-1], sample[-1], cal_sd / 100, -1)
                        tables['solver_audit'].append(dict(**meta, covariance=name, cal_sd_pct=cal_sd,
                                                           relative_objective_difference=gap))
                    if name == 'A' and cal_sd in (.005, .05, .5):
                        for pos, index in enumerate(scenarios):
                            level, seed = SCENARIOS[index]
                            if level not in (0., .5):
                                continue
                            diag = retrospective(p, pos, truth_z, target, true_gain[index], pred[pos], scale,
                                                 cal_sd / 100, sample[pos], flags[pos].any())
                            tables['linear_error'].append(dict(**meta, gain_sd_pct=level, gain_seed=seed,
                                                                 cal_sd_pct=cal_sd, cal_bias_pct=bias, **diag))
    dest = out / str(engine)
    dest.mkdir(parents=True, exist_ok=True)
    for key, entries in tables.items():
        compress = key == 'predictions'
        pd.DataFrame(entries).to_csv(dest / (key + ('.csv.gz' if compress else '.csv')), index=False,
                                     compression=GZIP if compress else None)
    print(f'Engine {engine}: sämtliche Profile und RF-Vergleiche gespeichert ({perf_counter()-begin:.1f} s)', flush=True)


def main(args):
    assert sha256((HERE / 'protocol.json').read_bytes()).hexdigest() == HASH
    assert sorted({n for n, _ in SCENARIOS}) == PROTOCOL['historical_design']['gain_sd_pct']
    assert sorted({seed for n, seed in SCENARIOS if n > 0}) == PROTOCOL['historical_design']['gain_seeds']
    args.out.mkdir(parents=True, exist_ok=True)
    math = verify_math()
    (args.out / 'math_audit.json').write_text(json.dumps(math, indent=2) + '\n')
    data = Development(args.h5, args.inner_archive)
    for engine in args.engines:
        fold(data, engine, args.out, args.forest_archive)
    pd.DataFrame(data.audit).to_csv(args.out / 'response_replay.csv', index=False)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--h5', type=Path, required=True)
    cli.add_argument('--inner-archive', type=Path, default=ARCHIVE)
    cli.add_argument('--forest-archive', type=Path, default=PHASE51 / 'run_data')
    cli.add_argument('--out', type=Path, default=HERE / 'run_data')
    cli.add_argument('--engines', type=int, nargs='+', default=ENGINES)
    main(cli.parse_args())
