"""Aggregate paired flight outcomes, projection diagnostics and the frozen decision."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import lsq_linear
from scipy.stats import spearmanr

from diagnostics import bounded_tangent
from models import CFG, ENGINES, FLIGHT, HERE, PHASE51, SCENARIOS, WORK

KEYS = ['mode', 'budget', 'level_pct', 'covariance', 'estimator']
NATIVE = ['pred_eff', 'pred_flow']
GZIP = {'method': 'gzip', 'mtime': 0}
FLOW_LIMIT = CFG['design']['strong_flow_threshold']


def process_metrics(prediction, out):
    subset_keys = ['mode', 'budget', 'level_pct']
    columns = []
    paired = []
    inverse_baselines = {'full': ('A', 'free'), 'missing': ('A', 'missing')}
    for keys, raw in prediction.groupby(subset_keys):
        for target in ('eff', 'flow'):
            err = (raw[f'pred_{target}'] - raw[f'true_{target}']) * 100
            data = raw.assign(error=err, ae=err.abs(), sq=err ** 2)
            for stratum, part in (('all', data), ('strong_flow', data.loc[data.true_flow <= FLOW_LIMIT])):
                detailed = part.groupby(['covariance', 'estimator', 'engine']).agg(
                    observations=('ae', 'size'), n_flights=('cycle', 'nunique'), mae_pp=('ae', 'mean'),
                    mse_pp=('sq', 'mean'), bias_pp=('error', 'mean'), health_boundary=('health_boundary', 'mean'))
                detailed['rmse_pp'] = np.sqrt(detailed.mse_pp)
                detailed = detailed.assign(**dict(zip(subset_keys, keys)), target=target, stratum=stratum)
                columns.append(detailed.reset_index())
                methods = [*inverse_baselines[keys[0]]]
                if keys[0] == 'full':
                    methods = [('A', 'fixed'), tuple(methods)]
                else:
                    methods = [tuple(methods)]
                left = ['covariance', 'estimator', *FLIGHT, 'seed']
                packed = part.set_index(left).sort_index()
                for base in methods:
                    control = packed.loc[base, ['ae', 'sq', 'error']]
                    for candidate in packed.index.droplevel([2, 3, 4]).unique():
                        if candidate == base:
                            continue
                        delta = packed.loc[candidate, ['ae', 'sq', 'error']] - control
                        assert delta.notna().all().all()
                        for engine, frame in delta.groupby(level='engine'):
                            paired.append(dict(zip(subset_keys, keys), stratum=stratum, target=target,
                                               against_covariance=base[0], against_estimator=base[1],
                                               covariance=candidate[0], estimator=candidate[1], engine=int(engine),
                                               delta_mae_pp=frame.ae.mean(), delta_bias_pp=frame.error.mean(),
                                               delta_rmse_pp=np.sqrt(packed.loc[(*candidate, engine)].sq.mean()) -
                                               np.sqrt(packed.loc[(*base, engine)].sq.mean()),
                                               median_delta_abs_pp=frame.ae.median(),
                                               fraction_lower_ae=(frame.ae < 0).mean()))
    detailed = pd.concat(columns, ignore_index=True)
    stats = detailed.groupby([*KEYS, 'target', 'stratum']).agg(
        n_flights=('n_flights', 'sum'), n_engines=('engine', 'nunique'),
        mae_pp=('mae_pp', 'mean'), rmse_pp=('rmse_pp', 'mean'),
        bias_pp=('bias_pp', 'mean'), health_boundary=('health_boundary', 'mean')).reset_index()
    detailed.to_csv(out / 'health_by_engine.csv', index=False)
    stats.to_csv(out / 'health_macro.csv', index=False)
    pd.DataFrame(paired).to_csv(out / 'paired_by_engine.csv', index=False)
    return detailed, stats


def replay(prediction, historical, out):
    fallback = WORK / 'b2_thermodynamic_framework' / 'ARCHIVED_A_REPLAY.csv.gz'
    if not historical.exists():
        historical = fallback
    wanted = ['engine', 'cycle', 'budget', 'method', 'weight', 'seed', 'offset_sd_pct', *NATIVE]
    archived = pd.read_csv(historical, usecols=wanted).rename(columns={'offset_sd_pct': 'level_pct'})
    checks = []
    for mode, name, est, old, weight in (
        ('full', 'A', 'fixed', 'J2', 'shrink'),
        ('full', 'A', 'free', 'exact_free', 'shrink'),
        ('full', 'historical', 'R', 'R', 'none'),
        ('full', 'historical', 'R_noNc', 'R_noNc', 'none'),
        ('missing', 'A', 'missing', 'J2_noNc', 'shrink'),
        ('missing', 'historical', 'R_noNc', 'R_noNc', 'none'),
    ):
        a = prediction.query('mode == @mode and covariance == @name and estimator == @est')
        b = archived.query('method == @old and weight == @weight')
        key = [*FLIGHT, 'budget', 'level_pct', 'seed']
        c = a.merge(b, on=key, validate='one_to_one', suffixes=('', '_archive'))
        if historical != fallback:
            assert len(c) == len(a), (mode, name, est, old, len(c), len(a))
        if c.empty:
            continue
        diff = c[NATIVE].to_numpy() - c[[f'{column}_archive' for column in NATIVE]].to_numpy()
        np.testing.assert_allclose(diff, 0., rtol=0., atol=3e-7 if est == 'free' else 1e-10)
        checks.append(dict(archive=historical.name, mode=mode, method=old, rows=len(c),
                           max_native_abs=float(np.abs(diff).max())))
    pd.DataFrame(checks).to_csv(out / 'baseline_replay.csv', index=False)
    return checks


def decision(detailed, macro, information, out):
    gate = CFG['decision']
    primary = [('full', gate['primary_gain_sd_pct'], 'free'), ('missing', 0., 'missing')]
    results, details = {}, []
    eff_guards = []
    for mode, level, est in primary:
        budget = gate['primary_budget']
        target = 'flow'
        data = macro.query('mode == @mode and level_pct == @level and budget == @budget and target == @target')
        comparison = data.query('stratum == "all"').set_index(['covariance', 'estimator']).mae_pp
        severity = data.query('stratum == "strong_flow"').set_index(['covariance', 'estimator']).mae_pp
        found = detailed.query('mode == @mode and level_pct == @level and budget == @budget and '
                               'target == @target and estimator == @est and stratum == "all"')
        engine = found.pivot(index='engine', columns='covariance', values='mae_pp')
        best_hist = min(comparison.loc[('A', est)], comparison.loc[('historical', 'R_noNc')])
        if mode == 'full':
            best_hist = min(best_hist, comparison.loc[('A', 'fixed')], comparison.loc[('historical', 'R')])
        a, b, c = [comparison.loc[(name, est)] for name in ('A', 'B', 'C')]
        ratios = information.query('mode == @mode and budget == @budget and estimator == @est').pivot(
            index=FLIGHT, columns='covariance', values='lambda_min')
        info_ratio = float((ratios.C / ratios.A).median())
        gains = dict(vs_A=1 - c / a, vs_B=1 - c / b)
        wins = int((engine.C < engine.A).sum())
        checks = dict(gain_vs_A=gains['vs_A'] >= gate['minimum_relative_flow_mae_gain_vs_A_and_B'],
                      gain_vs_B=gains['vs_B'] >= gate['minimum_relative_flow_mae_gain_vs_A_and_B'],
                      historical=bool(c < best_hist),
                      four_engine_wins=wins >= gate['minimum_engine_wins_vs_A_in_each_primary_case'],
                      strong_flow=bool(severity.loc[('C', est)] <= gate['maximum_strong_flow_MAE_ratio_vs_A_each_primary_case'] *
                                       severity.loc[('A', est)]),
                      information=info_ratio >= gate['minimum_median_information_ratio_vs_A'])
        results.update({f'{mode}_{k}': bool(v) for k, v in checks.items()})
        details.append(dict(mode=mode, level_pct=level, A=float(a), B=float(b), C=float(c),
                            best_historical=float(best_hist), relative_gains={k: float(v) for k, v in gains.items()},
                            strong_A=float(severity.loc[('A', est)]), strong_C=float(severity.loc[('C', est)]),
                            wins=wins, median_weak_information_ratio=info_ratio,
                            by_engine_C_minus_A=(engine.C - engine.A).to_dict()))
    for budget in CFG['design']['budgets']:
        try_clean = macro.query('mode=="full" and level_pct==0 and budget==@budget and '
                               'estimator=="fixed" and stratum=="all"')
        pair = try_clean.pivot(index='target', columns='covariance', values='mae_pp')
        ratio = pair.C / pair.A
        results[f'clean_safeguard_{budget}'] = bool((ratio <= gate['maximum_clean_MAE_ratio_vs_A_each_target_and_budget']).all())
        eff_guards.append(dict(budget=budget, ratio=ratio.to_dict()))
    results['full_local_rank'] = bool(information.query('covariance == "C"')['rank'].eq(2).all())
    verdict = dict(go_phase54b=all(results.values()), checks=results, primary_cases=details, clean_checks=eff_guards)
    (out / 'phase54b_gate.json').write_text(json.dumps(verdict, indent=2) + '\n')
    return verdict


def contrasts(predictions, out):
    scheme = pd.read_csv(WORK / 'b2_identifiability' / 'target_overlap_matched.csv')
    scheme = scheme.loc[scheme.W_support]
    books = [*KEYS, 'seed']
    results = []
    for key, group in predictions.query('level_pct in [0., .5]').groupby(books):
        forecast = group.set_index(FLIGHT)[NATIVE]
        for target, part in scheme.groupby('contrast'):
            k = 0 if target == 'eff' else 1
            base = [forecast.loc[pd.MultiIndex.from_frame(part[[f'engine_{s}', f'cycle_{s}']])].to_numpy()
                    for s in ('a', 'b')]
            diff = (base[1] - base[0]) * 100
            actual = 100 * part[['contrast_delta_b_minus_a', 'anchor_delta_b_minus_a']].to_numpy()
            masks = {'all': np.ones(len(part), bool)}
            if target == 'flow':
                masks['hard_1_to_4'] = (part.engine_a.le(4) & part.engine_b.le(4)).to_numpy()
            for subset, mask in masks.items():
                anchor_err = diff[mask, 1-k] - actual[mask, 1]
                err = diff[mask, k] - actual[mask, 0]
                results.append(dict(zip(books, key), contrast=target, subset=subset, n_pairs=int(mask.sum()),
                    directions_correct=int(np.sum(np.sign(diff[mask, k]) == np.sign(actual[mask, 0]))),
                    contrast_mae_pp=np.abs(err).mean(), contrast_bias_pp=err.mean(),
                    anchor_mae_pp=np.abs(anchor_err).mean(), anchor_bias_pp=anchor_err.mean()))
    pd.DataFrame(results).to_csv(out / 'cross_target_contrasts.csv', index=False)


def rank_association(x, y):
    if x.nunique() < 2 or y.nunique() < 2:
        return np.nan
    return float(spearmanr(x, y).statistic)


def projection_summary(outer, inner, out):
    for name, dataset, keys in (
        ('outer', outer, ['mode', 'estimator', 'budget', 'level_pct']),
        ('inner', inner, ['budget']),
    ):
        results = []
        for key, group in dataset.groupby(keys):
            if name == 'outer':
                flags = [('all', group), ('active', group[group.health_boundary]),
                         ('interior', group[~group.health_boundary]),
                         ('truth_outside_box', group[group.truth_outside_box])]
            else:
                flags = [('all', group)]
            for stratum, rows in flags:
                if rows.empty:
                    continue
                tag = dict(zip(keys, key if isinstance(key, tuple) else (key,)), stratum=stratum)
                row = dict(**tag, n_scores=len(rows), median_weak_fraction=rows.weak_energy_fraction.median(),
                           median_orthogonal_fraction=rows.orthogonal_energy_fraction.median(),
                           median_gain_fraction=rows.gain_energy_fraction.median(),
                           median_weak_amplification=rows.weak_gain.median(),
                           median_formal_flow_sd_pp=rows.flow_weight_norm_pp.median(),
                           median_weak_flow_loading=rows.weak_flow_loading.median())
                for target in ('eff', 'flow'):
                    exact = rows[f'exact_{target}_pp'] if name == 'outer' else None
                    linear = rows[f'linear_{target}_pp']
                    row[f'linear_{target}_bias_pp'] = linear.mean()
                    row[f'linear_{target}_sd_pp'] = linear.std()
                    if exact is None:
                        continue
                    tangent = rows[f'bounded_{target}_pp']
                    row[f'exact_{target}_mae_pp'] = exact.abs().mean()
                    row[f'exact_{target}_bias_pp'] = exact.mean()
                    row[f'exact_{target}_sd_pp'] = exact.std()
                    row[f'unbounded_tangent_mismatch_{target}_pp'] = (linear - exact).abs().mean()
                    row[f'bounded_tangent_mismatch_{target}_pp'] = (tangent - exact).abs().mean()
                    row[f'rho_bounded_vs_exact_{target}'] = rank_association(tangent, exact)
                    for feature in ('eff_direction', 'flow_direction', 'gain_direction',
                                    'weak_score', 'strong_score', 'orthogonal_norm', 'weak_gain',
                                    'error_norm', 'flow_weight_norm_pp'):
                        row[f'rho_{feature}_vs_abs_{target}'] = rank_association(rows[feature].abs(), exact.abs())
                    row[f'rho_signed_weak_vs_{target}'] = rank_association(rows.weak_score, exact)
                results.append(row)
        pd.DataFrame(results).to_csv(out / f'{name}_projection_summary.csv', index=False)


def information_error_link(pred, info, out):
    records, strata = [], []
    tags = ['mode', 'budget', 'estimator']
    geometric = info.set_index([*tags, 'covariance', *FLIGHT]).sort_index()
    for key, frame in pred.query('estimator in ["fixed", "free", "missing"]').groupby([*tags, 'level_pct']):
        if key[-1] not in (0., .5):
            continue
        for target in ('eff', 'flow'):
            err = (frame[f'pred_{target}'] - frame[f'true_{target}']).abs() * 100
            error = frame.assign(ae=err).groupby(['covariance', *FLIGHT]).ae.mean().unstack(0)
            baseline = geometric.loc[(*key[:3], 'A')].loc[error.index]
            for name in error:
                ours = geometric.loc[(*key[:3], name)].loc[error.index]
                ratio = ours.lambda_min / baseline.lambda_min
                improvement = error.A - error[name]
                row = dict(zip([*tags, 'level_pct'], key), target=target, covariance=name)
                records.append(dict(**row, median_Q_ratio=ratio.median(), share_Q_higher=(ratio > 1).mean(),
                                    share_lower_AE=(improvement > 0).mean(),
                                    rho_log_Q_vs_error_reduction=rank_association(np.log(ratio), improvement),
                                    rho_flow_formal_sd_vs_AE=rank_association(ours.flow_sd_pp, error[name]),
                                    rho_weak_gain_vs_AE=rank_association(ours.weak_amplification, error[name])))
                for feature in ('coverage_fraction', 'healthy_support_fraction'):
                    for subset, mask in (('all_points_covered', ours[feature].eq(1.)), ('partly_outside', ours[feature].lt(1.))):
                        if mask.any():
                            strata.append(dict(**row, coverage_type=feature, subset=subset,
                                               n_flights=int(mask.sum()), mae_pp=error[name][mask].mean(),
                                               paired_delta_mae_pp=-improvement[mask].mean()))
    pd.DataFrame(records).to_csv(out / 'information_error_link.csv', index=False)
    pd.DataFrame(strata).to_csv(out / 'coverage_performance.csv', index=False)


def numerical_control():
    rng = np.random.default_rng(5354)
    for dimension in (2, 3):
        design, error = rng.normal(size=(28, dimension)), rng.normal(size=28)
        lo, hi = np.full(dimension, -.01), np.full(dimension, .015)
        free = np.linalg.lstsq(design, error, rcond=None)[0]
        actual = bounded_tangent(design, error, lo, hi, free)
        scipy = lsq_linear(design, error, bounds=(lo, hi), tol=1e-14)
        np.testing.assert_allclose(actual, scipy.x, atol=1e-9, rtol=1e-8)
    return True


def gain_metrics(prediction, out):
    gain = prediction.query('mode == "full" and estimator == "free"').copy()
    gain['error'] = (gain.estimated_gain - gain.true_gain) * 100
    gain['ae'], gain['sq'] = gain.error.abs(), gain.error ** 2
    rows = gain.groupby(['covariance', 'budget', 'level_pct']).agg(
        n=('ae', 'size'), mae_gain_pp=('ae', 'mean'), mse_gain_pp=('sq', 'mean'),
        bias_gain_pp=('error', 'mean'), fraction_gain_boundary=('gain_boundary', 'mean'))
    rows['rmse_gain_pp'] = np.sqrt(rows.pop('mse_gain_pp'))
    rows.to_csv(out / 'gain_metrics.csv')


def main(args):
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    fold_paths = [args.raw / 'folds' / str(engine) for engine in ENGINES]
    tables = {}
    for file in sorted(fold_paths[0].glob('*.csv')):
        tables[file.stem] = pd.concat([pd.read_csv(folder / file.name) for folder in fold_paths], ignore_index=True)
    assert len(tables['mean_gate']) == 6 and len(tables['mean_inner_validation']) == 30
    p, info = tables['predictions'], tables['information']
    assert np.isfinite(p[NATIVE]).all().all() and p[FLIGHT].drop_duplicates().shape[0] == 390
    assert not p.duplicated([*KEYS, *FLIGHT, 'seed']).any()
    assert info['rank'].eq(2).all()
    assert not info.duplicated(['mode', 'budget', 'estimator', 'covariance', *FLIGHT]).any()
    audit = pd.read_csv(args.raw / 'response_split_audit.csv')
    assert len(audit) == 41
    assert len(tables['solver_audit']) == 48
    failed = tables['mean_gate'].loc[~tables['mean_gate'].passed, 'outer']
    if len(failed) < len(ENGINES):
        p = pd.concat([p, p.loc[p.engine.isin(failed) & p.covariance.eq('C')].assign(covariance='D')])
        info = pd.concat([info, info.loc[info.engine.isin(failed) & info.covariance.eq('C')].assign(covariance='D')])
        tables['predictions'], tables['information'] = p, info
    archive = replay(p, args.phase51, out)
    detailed, macro = process_metrics(p, out)
    verdict = decision(detailed, macro, info, out)
    contrasts(p, out)
    projection_summary(tables['outer_projections'], tables['inner_projections'], out)
    information_error_link(p, info, out)
    gain_metrics(p, out)
    for name, table in tables.items():
        compress = name in ('predictions', 'outer_projections', 'inner_projections', 'reference_response_ablation')
        table.to_csv(out / (name + ('.csv.gz' if compress else '.csv')), index=False,
                     compression=GZIP if compress else None)
    audit.to_csv(out / 'response_split_audit.csv', index=False)
    audit_data = dict(n_flights=390, predictions=len(p), all_predictions_finite=True, numerical_rank_two=True,
                      nested_calibration_splits=30, unique_forward_fits=len(audit),
                      n_replayed_oof_rows=int(audit.loc[audit.max_archive_error_gap.notna(), 'n_held'].sum()),
                      replay_checks=archive, independent_bounded_tangent_control=numerical_control(),
                      independent_profile_checks=len(tables['solver_audit']),
                      largest_profile_gap=float(tables['solver_audit'].relative_objective_gap.max()))
    (out / 'audit.json').write_text(json.dumps(audit_data, indent=2) + '\n')
    print(json.dumps(verdict, indent=2))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--raw', type=Path, default=HERE / 'run_data')
    cli.add_argument('--out', type=Path, default=HERE / 'results')
    cli.add_argument('--phase51', type=Path, default=PHASE51 / 'predictions_by_flight.csv.gz')
    main(cli.parse_args())
