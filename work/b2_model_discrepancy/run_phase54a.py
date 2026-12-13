"""Run Phase 5.4a using frozen DS05 designs, engines and gain draws."""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from models import (ARCHIVE, CFG, ENGINES, FLIGHT, FULL, GROUPS, HERE, MC, NC, OFFSET_SCALE,
                    PHASE51, SCENARIOS, SENSORS, WITHOUT, Conditional, Development, Profile,
                    forest_archive, healthy, native_design, temporal_rho, working_arrays)
from diagnostics import information, limited_mean, projection, residualize, sensitivity_change
from profile_inverse import MAX_BETA, active_box
from selection import time_whiten

PROTOCOL_SHA = '7488040b7c0d7ec784183a2ed38782c06e5f822de591417f458832af0dfe3a26'
CHANNELS = {'full': FULL, 'missing': WITHOUT}
BUDGETS = tuple(CFG['design']['budgets'])
CORR_SUBTYPES = ('A', 'C')


def by_flight(data, rows, budget):
    for (engine, cycle), group in data.ids.iloc[rows].groupby(FLIGHT).indices.items():
        local = np.searchsorted(rows, data.s4[engine, cycle]) if budget == 8 else group
        assert np.isin(local, group).all() and len(local) == budget
        yield int(engine), int(cycle), local


def time_model(data, rows, errors, calibration, regime, model, channels, budget):
    white = calibration.whiteners(model, channels)[regime]
    colored = (white @ (errors - calibration.error_center)[:, channels, None]).squeeze(-1)
    return temporal_rho([colored[r] for _, _, r in by_flight(data, rows, budget)])


def plane_for_group(group):
    return [SENSORS.index(sensor) for sensor in GROUPS[group]]


def within_error_report(tables, outer, inner, data, child, cv, error, calibrator, time_cache):
    positions = np.searchsorted(child.held, cv)
    rw = child.residual[positions]
    healthy_ratio = child.healthy_ratio[positions]
    columns = dict(outer=int(outer), inner=int(inner))
    sd = np.sqrt(np.diag(calibrator.constant))
    for study_mask, selection in (('all', np.ones(len(cv), bool)),
                                  ('early_1_to_10', data.cycles[cv] <= healthy.EARLY_MAX_CYCLE),
                                  ('early_covered', (data.cycles[cv] <= healthy.EARLY_MAX_CYCLE) &
                                   (healthy_ratio <= 1.) & ~child.healthy_outside[positions])):
        for j, sensor in enumerate(SENSORS):
            r, e = rw[selection, j], error[selection, j]
            tables['error_sources'].append(dict(**columns, stratum=study_mask, sensor=sensor,
                                               n=len(e), healthy_residual_avg=r.mean(),
                                               healthy_residual_rmse=np.sqrt(np.mean(r ** 2)),
                                               forward_error_avg=e.mean(), forward_error_sd=e.std(),
                                               forward_error_rmse=np.sqrt(np.mean(e ** 2)),
                                               healthy_std_rmse=np.sqrt(np.mean(r ** 2)) / sd[j],
                                               forward_std_rmse=np.sqrt(np.mean(e ** 2)) / sd[j]))
    c = np.corrcoef(error, rowvar=False)
    for i, sensor in enumerate(SENSORS):
        for j in range(i + 1, len(SENSORS)):
            tables['sensor_correlations'].append(dict(**columns, sensor_i=sensor, sensor_j=SENSORS[j],
                                                       correlation=c[i, j]))
    for group in GROUPS:
        indices = plane_for_group(group)
        pair = c[np.ix_(indices, indices)][np.triu_indices(len(indices), k=1)]
        for budget in BUDGETS:
            white_errors = (error[:, indices] - error[:, indices].mean(axis=0)) / sd[indices]
            rho, _ = temporal_rho([white_errors[r] for _, _, r in by_flight(data, cv, budget)])
            time_cache.append(dict(**columns, group=group, budget=budget, empirical_rho=rho,
                                   signed_mean_sensor_correlation=pair.mean(),
                                   mean_abs_sensor_correlation=np.abs(pair).mean()))


def calibrate_mean(data, outer, outer_cal, tables):
    checks = []
    for inner in ENGINES[ENGINES != outer]:
        child = data.fit((outer, inner))
        cv = child.held[data.units[child.held] == inner]
        fit_rows, errors = data.oof((outer, inner))
        assert not np.isin(data.units[fit_rows], (outer, inner)).any()
        assert np.all(data.units[cv] == inner)
        cal = Conditional(data.w[fit_rows], errors, data.units[fit_rows], child.model.r_scale.scale_)
        regime, cov_ratio = cal.regime(data.w[cv])
        cv_pos = np.searchsorted(child.held, cv)
        err = child.error[cv_pos]
        base, slopes = native_design(child, data.w[cv])
        white = cal.whiteners('C', FULL)[regime]
        a, g, d = working_arrays(slopes, child.reference[cv_pos, NC] + base[:, NC], white, FULL)
        raw_delta = (white @ cal.mean_delta(data.w[cv], regime)[..., None]).squeeze(-1)
        whitened_error = (white @ err[..., None]).squeeze(-1)
        for name in ('A', 'B', 'C'):
            weights = cal.whiteners(name, FULL)[regime]
            weighted = (weights @ err[..., None]).squeeze(-1)
            # Zero-mean marginal Gaussian log score, omitting the common normalizing constant.
            log_score = .5 * np.sum(weighted**2, axis=1) - np.linalg.slogdet(weights)[1]
            tables['inner_covariance_scores'].append(dict(outer=int(outer), inner=int(inner),
                covariance=name, n_rows=len(cv), n_supported=int((regime < 3).sum()),
                mean_log_score=log_score.mean(), mean_weighted_mse=np.mean(weighted**2)))
        bounds = child.model.y_scale.transform(data.y[child.train])
        lo, hi = bounds.min(0), bounds.max(0)
        inner_summary = []
        inner_data = []
        common_base, common_slopes = native_design(child, data.w[cv])
        common_white = outer_cal.whiteners('A', FULL)[np.zeros(len(cv), dtype=int)]
        a_common, g_common, d_common = working_arrays(
            common_slopes, child.reference[cv_pos, NC] + common_base[:, NC], common_white, FULL)
        e_common = (common_white @ err[..., None]).squeeze(-1)
        for _, cycle, r in by_flight(data, cv, 8):
            cv_truth = data.y[cv[r[0]]]
            truth_z = child.model.y_scale.transform(cv_truth[None])[0]
            rr = whitened_error[r].ravel()
            aa, gg, dd = a[r].reshape(-1, 2), g[r].ravel(), d[r].reshape(-1, 2)
            support = np.repeat(regime[r] < 3, len(FULL))
            correction = limited_mean(raw_delta[r].ravel(), aa, gg, MC['retained_diagnostic_component'], support)
            tangent = residualize(aa, gg + dd @ truth_z)
            gain = gg + dd @ truth_z
            operator = np.linalg.pinv(tangent)
            scaled = np.array([operator @ residualize(x, gain) for x in (rr, rr - correction)])
            native = scaled * child.model.y_scale.scale_ * 100
            inner_summary.append([*np.abs(native).ravel(), np.mean(rr ** 2), np.mean((rr - correction) ** 2)])
            inner_data.append(dict(outer=int(outer), inner=int(inner), n_cal_train=len(fit_rows),
                                   cycle=cycle, mean_correction_norm=np.linalg.norm(correction),
                                   covariance_coverage=(regime[r] < 3).mean(),
                                   healthy_coverage=(child.healthy_ratio[cv_pos[r]] <= 1).mean(),
                                   median_W_distance_ratio=np.median(cov_ratio[r])))
        mae_eff, mae_flow, d_eff, d_flow, mse, d_mse = np.mean(inner_summary, axis=0)
        checks.append((mae_eff, mae_flow, d_eff, d_flow, mse, d_mse))
        tables['mean_inner_validation'].append(dict(outer=int(outer), inner=int(inner), n_cal_train=len(fit_rows),
            n_inner_flights=len(inner_summary), baseline_eff_mae_pp=mae_eff, baseline_flow_mae_pp=mae_flow,
            corrected_eff_mae_pp=d_eff, corrected_flow_mae_pp=d_flow, baseline_sensor_mse=mse,
            corrected_sensor_mse=d_mse))
        tables['inner_support'].extend(inner_data)
        within_error_report(tables, outer, inner, data, child, cv, err, outer_cal, tables['group_stability'])
        # Historic working whitening is for descriptive diagnostics only; never used in inner gate.
        for budget in BUDGETS:
            for _, cycle, r in by_flight(data, cv, budget):
                y = data.y[cv[r[0]]]
                truth_z = child.model.y_scale.transform(y[None])[0]
                aa = a_common[r].reshape(-1, 2)
                gg, dd = g_common[r].ravel(), d_common[r].reshape(-1, 2)
                e = e_common[r].ravel()
                values = projection(aa, gg, dd, e + aa @ truth_z, truth_z, 0., child.model.y_scale.scale_,
                                    True, lo, hi, MAX_BETA, False)
                tables['inner_projections'].append(dict(outer=int(outer), inner=int(inner), cycle=cycle,
                                                       budget=budget, **values))
    a = np.array(checks)
    m = a.mean(axis=0)
    stable = np.sum(a[:, 3] < a[:, 1])
    passed = (m[3] <= (1 - MC['min_gain_inner_flow']) * m[1] and
              m[5] <= (1 - MC['min_gain_inner_sensor_mse']) * m[4] and
              m[2] <= MC['max_inner_efficiency_ratio'] * m[0] and stable >= MC['min_inner_engine_wins'])
    tables['mean_gate'].append(dict(outer=int(outer), passed=bool(passed), wins=int(stable),
                                   gain_flow=1 - m[3] / m[1], gain_sensor_mse=1 - m[5] / m[4],
                                   ratio_efficiency=m[2] / m[0]))
    return bool(passed)


def row_array(array, r, rho):
    result = time_whiten(array[r], rho, 0)
    return result.reshape(-1, 2) if array.ndim == 3 else result.ravel()


def fit_flight(a, g, d, x, lo, hi, setting):
    problem = Profile(a, g, d, x, lo, hi)
    if setting == 'free':
        return problem.exact(0.)
    return problem.known(), np.zeros(len(x)) if setting == 'fixed' else np.full(len(x), np.nan)


def solver_audit(a, g, d, x, lo, hi, z, beta):
    def residual(q):
        return a @ q[:2] + q[2] * (g + d @ q[:2]) - x
    lower, upper = np.r_[lo, -MAX_BETA], np.r_[hi, MAX_BETA]
    start = (lo + hi) / 2
    checks = [least_squares(residual, np.r_[start, q], bounds=(lower, upper),
                             xtol=1e-12, ftol=1e-12, gtol=1e-12) for q in (-25., 0., 25.)]
    exact = np.sum(residual(np.r_[z, beta]) ** 2)
    other = min(2 * f.cost for f in checks if f.success)
    gap = abs(exact - other) / max(1., other)
    assert gap < 1e-7, gap
    return gap


def population_changes(fits, held, w, fit, base, slopes, sd):
    center = np.broadcast_to(fit.model.y_scale.mean_, (len(held), 2))
    ref_delta, base_delta, slope_delta = [], [], []
    for child in fits:
        pos = np.searchsorted(child.held, held)
        np.testing.assert_array_equal(child.held[pos], held)
        ref_delta.append(child.reference[pos] - fit.reference)
        base_delta.append(child.model.predict(w, center) - base)
        slope_delta.append(child.model.native_sensitivity(w) * sd - slopes)
    return np.stack(ref_delta), np.stack(base_delta), np.stack(slope_delta)


def run_fold(data, outer, tables, forest_files):
    start = perf_counter()
    outer_fit = data.fit((outer,))
    rows, errors = data.oof((outer,))
    assert np.array_equal(rows, outer_fit.train)
    fit, held = outer_fit, outer_fit.held
    w = data.w[held]
    assert set(data.units[held]) == {outer}
    cov = Conditional(data.w[rows], errors, data.units[rows], fit.model.r_scale.scale_)
    gate_passed = calibrate_mean(data, outer, cov, tables)
    base, slopes = native_design(fit, w)
    center, sd = fit.model.y_scale.mean_, fit.model.y_scale.scale_
    limits = fit.model.y_scale.transform(data.y[fit.train])
    lo, hi = limits.min(0), limits.max(0)
    child_engines = ENGINES[ENGINES != outer]
    children = [data.fit((outer, inner)) for inner in child_engines]
    ref_delta, base_delta, slope_delta = population_changes(children, held, w, fit, base, slopes, sd)
    regime, distance = cov.regime(w)
    regime_train, _ = cov.regime(data.w[rows])
    observations, injected_gain, forest, no_nc = forest_archive(data, fit, outer, forest_files)
    centered = observations - base[None]
    for row in cov.regimes:
        tables['covariance_regimes'].append(dict(outer=int(outer), **row))
    for mode, channels in CHANNELS.items():
        weight = {name: cov.whiteners(name, channels)[regime] for name in ('A', 'B', 'C')}
        arrays = {}
        for name, white in weight.items():
            arrays[name] = (*working_arrays(slopes, fit.reference[:, NC] + base[:, NC], white, channels),
                            np.einsum('rij,krj->kri', white, centered[:, :, channels]))
        d_slopes = np.einsum('rij,krjl->kril', weight['A'], slope_delta[:, :, channels, :])
        d_ref = np.einsum('rij,krj->kri', weight['A'], ref_delta[:, :, channels])
        d_base = np.einsum('rij,krj->kri', weight['A'], base_delta[:, :, channels])
        raw_delta = np.einsum('rij,rj->ri', weight['C'], cov.mean_delta(w, regime)[:, channels])
        for budget in BUDGETS:
            rho = {}
            for name in CORR_SUBTYPES:
                raw, rho[name] = time_model(data, rows, errors, cov, regime_train, name, channels, budget)
                tables['temporal_parameters'].append(dict(engine=int(outer), mode=mode, budget=budget,
                                                           covariance=name, raw_rho=raw, fitted_rho=rho[name]))
            for rank, (_, cycle, r) in enumerate(by_flight(data, held, budget)):
                meta = dict(engine=int(outer), cycle=cycle, mode=mode, budget=budget)
                pin = np.arange(len(SCENARIOS)) if mode == 'full' else np.array([0])
                # All estimators see identical fixed rows and no outer labels.
                combos = [('A', 'A', 0.), ('B', 'B', 0.), ('C', 'C', 0.),
                          ('A_time', 'A', rho['A']), ('C_time', 'C', rho['C'])]
                if gate_passed:
                    combos.append(('D', 'C', 0.))
                results = []
                for name, src, corr in combos:
                    a, g, d, x = arrays[src]
                    a, g, d = (row_array(q, r, corr) for q in (a, g, d))
                    x = time_whiten(x[pin][:, r], corr, 1).reshape(len(pin), -1)
                    if name == 'D':
                        support = np.repeat(regime[r] < 3, len(channels))
                        correction = limited_mean(raw_delta[r].ravel(), a, g,
                                                  MC['retained_diagnostic_component'], support)
                        x = x - correction
                        ix = int(np.flatnonzero(channels == NC)[0]) if NC in channels else None
                        if ix is not None:
                            # Mean change is before sensor gain. Recover native Nc correction.
                            nc_delta = np.linalg.solve(weight[src][r], correction.reshape(len(r), -1, 1))[:, ix, 0]
                            g = g + (weight[src][r, :, ix] * nc_delta[:, None] * OFFSET_SCALE).ravel()
                    settings = ('fixed', 'free') if mode == 'full' else ('missing',)
                    for setting in settings:
                        z, beta = fit_flight(a, g, d, x, lo, hi, setting)
                        assert np.isfinite(z).all()
                        results.append((name, setting, z, beta, a, g, d, x))
                        v = g if setting == 'free' else None
                        _, _, s, _ = information(a, v)
                        tables['information'].append(dict(**meta, covariance=name, estimator=setting,
                            lambda_min=s[-1] ** 2, condition=s[0] / s[1], rank=int((s > 1e-10*s[0]).sum()),
                            weak_amplification=1 / s[-1], flow_sd_pp=np.linalg.norm(np.linalg.pinv(
                                residualize(a, v))[1]) * sd[1] * 100,
                            coverage_fraction=(regime[r] < 3).mean(), W_distance_ratio_max=distance[r].max(),
                            healthy_support_fraction=((fit.healthy_ratio[r] <= 1.) & ~fit.healthy_outside[r]).mean()))
                        if setting == 'free' and rank == 8 and name in ('A', 'B', 'C', 'C_time'):
                            gap = solver_audit(a, g, d, x[-1], lo, hi, z[-1], beta[-1])
                            tables['solver_audit'].append(dict(**meta, covariance=name, relative_objective_gap=gap))
                # Scoring and error projections take place only after all predictions on this flight.
                target = data.y[held[r[0]]]
                assert np.all(data.y[held[r]] == target) and np.all(injected_gain[:, r] == injected_gain[:, r[:1]])
                truth_z = (target - center) / sd
                common = dict(**meta, true_eff=target[0], true_flow=target[1])
                for name, setting, z, beta, a, g, d, x in results:
                    fitted = center + z * sd
                    active = active_box(z, lo, hi)
                    for j, scenario in enumerate(pin):
                        level, seed = SCENARIOS[scenario]
                        b = injected_gain[scenario, r[0]]
                        keys = dict(**common, covariance=name, estimator=setting, level_pct=level, seed=seed)
                        outcome = dict(pred_eff=fitted[j, 0], pred_flow=fitted[j, 1], estimated_gain=beta[j]*OFFSET_SCALE,
                                       health_boundary=active[j], gain_boundary=abs(beta[j]) >= MAX_BETA - 1e-7)
                        tables['predictions'].append(dict(**keys, true_gain=b, **outcome))
                        if name == 'A' and level in (0., .5):
                            exact_error = (fitted[j] - target) * 100
                            info = projection(a, g, d, x[j], truth_z, b / OFFSET_SCALE, sd, setting == 'free',
                                              lo, hi, MAX_BETA, True)
                            tables['outer_projections'].append(dict(**keys, **outcome,
                                truth_outside_box=np.any((truth_z < lo) | (truth_z > hi)),
                                exact_eff_pp=exact_error[0], exact_flow_pp=exact_error[1], **info))
                    if name == 'A':
                        v = g if setting == 'free' else None
                        ds = d_slopes[:, r].reshape(len(child_engines), -1, 2)
                        projected = sensitivity_change(a, v, a[None] + ds)
                        tables['sensitivity_stability'].append(dict(**meta, estimator=setting, **projected))
                        operator = np.linalg.pinv(residualize(a, v))
                        for k, omit in enumerate(child_engines):
                            components = np.column_stack((d_ref[k, r].ravel(), d_base[k, r].ravel(), ds[k] @ truth_z))
                            norms = np.linalg.norm(components, axis=0)
                            # A shift of the model prediction changes observed minus predicted with opposite sign.
                            flow = -(operator[1] @ residualize(components, v)) * sd[1] * 100
                            tables['reference_response_ablation'].append(dict(**meta, estimator=setting,
                                omitted_engine=int(omit), ref_norm=norms[0], base_norm=norms[1], slope_norm=norms[2],
                                combined_norm=np.linalg.norm(components.sum(axis=1)),
                                ref_flow_pp=flow[0], base_flow_pp=flow[1], slope_flow_pp=flow[2],
                                combined_flow_pp=flow.sum()))
                forests = {'R_noNc': np.repeat(no_nc[r].mean(axis=0)[None], len(pin), axis=0)}
                if mode == 'full':
                    forests['R'] = forest[:, r].mean(axis=1)
                for name, values in forests.items():
                    for j, scenario in enumerate(pin):
                        level, seed = SCENARIOS[scenario]
                        tables['predictions'].append(dict(**common, covariance='historical', estimator=name,
                            level_pct=level, seed=seed, pred_eff=values[j,0], pred_flow=values[j,1],
                            true_gain=injected_gain[scenario,r[0]], estimated_gain=np.nan,
                            health_boundary=np.nan, gain_boundary=np.nan))
    print(f'Engine {outer}: {len(held) // 64} flights, D inner gate {gate_passed}, {perf_counter() - start:.1f} s', flush=True)


def main(args):
    assert sha256((HERE / 'protocol.json').read_bytes()).hexdigest() == PROTOCOL_SHA
    assert {sd for sd, _ in SCENARIOS} == set(CFG['design']['gain_sd_pct'])
    data = Development(args.h5, args.inner_archive)
    for outer in args.engines:
        tables = defaultdict(list)
        run_fold(data, outer, tables, args.forest_archive)
        staging = args.out / 'folds' / str(outer)
        staging.mkdir(parents=True, exist_ok=True)
        for name, payload in tables.items():
            pd.DataFrame(payload).to_csv(staging / f'{name}.csv', index=False)
    pd.DataFrame(data.audit).to_csv(args.out / 'response_split_audit.csv', index=False)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--h5', type=Path, required=True)
    cli.add_argument('--out', type=Path, default=HERE / 'run_data')
    cli.add_argument('--inner-archive', type=Path, default=ARCHIVE)
    cli.add_argument('--forest-archive', type=Path, default=PHASE51 / 'run_data')
    cli.add_argument('--engines', type=int, nargs='+', default=ENGINES)
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    main(args)
