"""Aggregate health outcomes, calibration accuracy, information recovery and prespecified decisions."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from calibration import HERE, WORK
from run_phase55a import GZIP, PROTOCOL, SDS
from models import ENGINES, PHASE51

KEYS = ['budget', 'gain_sd_pct', 'method', 'covariance', 'cal_sd_pct', 'cal_bias_pct']
FLIGHT = ['engine', 'cycle']
GAIN_KEYS = [*FLIGHT, 'budget', 'gain_sd_pct', 'gain_seed']
TARGETS = ('eff', 'flow')
THRESHOLD = PROTOCOL['decision']


def join_tables(raw_dir):
    parts = [raw_dir / str(engine) for engine in ENGINES]
    tables = {}
    for p in sorted(parts[0].glob('*.csv*')):
        tables[p.name.split('.')[0]] = pd.concat([pd.read_csv(x / p.name) for x in parts], ignore_index=True)
    truth, support = tables['gain_truth'], tables['support']
    assert len(truth) == 390 * 2 * 31 and len(support) == 780
    assert not truth.duplicated(GAIN_KEYS).any()
    assert not support.duplicated([*FLIGHT, 'budget']).any()
    p = tables['predictions'].merge(truth, on=GAIN_KEYS, validate='many_to_one')
    p = p.merge(support, on=[*FLIGHT, 'budget'], validate='many_to_one')
    p['cal_sd_pct'] = p.cal_sd_pct.fillna(-1.)
    assert p[FLIGHT].drop_duplicates().shape[0] == 390
    assert np.isfinite(p[['pred_eff', 'pred_flow']]).all().all()
    assert not p.duplicated([*KEYS, *FLIGHT, 'gain_seed']).any()
    assert p.groupby([*KEYS, 'gain_seed']).size().eq(390).all()
    comparable = p.query('method in ["J2_cal", "R_cal"]')
    assert comparable.groupby([*GAIN_KEYS, 'cal_sd_pct', 'cal_bias_pct']).cal_observation.nunique().eq(1).all()
    corrected = comparable.query('method == "R_cal"')
    np.testing.assert_allclose(corrected.estimated_gain, corrected.cal_observation, atol=1e-14, rtol=0.)
    assert corrected.gain_bound.isna().all()
    return p, tables


def summaries(pred, out):
    metrics = []
    for target in TARGETS:
        errors = 100 * (pred[f'pred_{target}'] - pred[f'true_{target}'])
        frame = pred.assign(err=errors, ae=errors.abs(), sq=errors ** 2)
        for group, q in (
            ('all', frame), ('strong_flow', frame[frame.true_flow <= PROTOCOL['historical_design']['strong_flow_limit']]),
            ('outside_target_box', frame[frame[f'outside_{target}_box']]),
            ('inside_target_box', frame[~frame[f'outside_{target}_box']]),
            ('outside_joint_hull', frame[~frame.inside_global_joint]),
            ('locally_supported', frame[frame.local_truth_support_fraction >= .75]),
            ('locally_unsupported', frame[frame.local_truth_support_fraction < .75]),
        ):
            tab = q.groupby([*KEYS, 'engine']).agg(
                n=('err', 'size'), n_flights=('cycle', 'nunique'), mae_pp=('ae', 'mean'),
                mse_pp=('sq', 'mean'), bias_pp=('err', 'mean'),
                error_floor_pp=(f'minimum_{target}_error_pp', 'mean'), boundary_fraction=(f'bound_{target}', 'mean'),
                gain_boundary=('gain_bound', 'mean')).reset_index()
            tab['rmse_pp'] = np.sqrt(tab.mse_pp)
            tab['stratum'], tab['target'] = group, target
            metrics.append(tab)
    engine = pd.concat(metrics, ignore_index=True)
    macro = engine.groupby([*KEYS, 'stratum', 'target']).agg(
        n=('n', 'sum'), n_flights=('n_flights', 'sum'), n_engines=('engine', 'nunique'),
        mae_pp=('mae_pp', 'mean'), rmse_pp=('rmse_pp', 'mean'), bias_pp=('bias_pp', 'mean'),
        error_floor_pp=('error_floor_pp', 'mean'), boundary_fraction=('boundary_fraction', 'mean'),
        gain_boundary=('gain_boundary', 'mean')).reset_index()
    labels = [*KEYS, 'stratum', 'target', 'n', 'n_flights', 'mae_pp', 'rmse_pp', 'bias_pp',
              'error_floor_pp', 'boundary_fraction', 'gain_boundary']
    combined = pd.concat([engine[[*labels, 'engine']].assign(aggregation='engine'),
                          macro[[*labels, 'n_engines']].assign(aggregation='macro')], ignore_index=True)
    combined.to_csv(out / 'calibration_health_metrics.csv', index=False)
    return engine, macro


def gain_metrics(p, out):
    q = p[p.estimated_gain.notna()].copy()
    q['error'] = 100 * (q.estimated_gain - q.true_gain)
    q['cal_error'] = 100 * (q.cal_observation - q.true_gain)
    q['ae'], q['sq'] = q.error.abs(), q.error ** 2
    group = [*KEYS, 'engine']
    per_engine = q.groupby(group).agg(n=('error', 'size'), mae_gain_pp=('ae', 'mean'),
                          mse_gain_pp=('sq', 'mean'), bias_gain_pp=('error', 'mean'),
                          observation_mae_pp=('cal_error', lambda x: x.abs().mean()),
                          estimate_at_limit=('gain_bound', 'mean')).reset_index()
    per_engine['rmse_gain_pp'] = np.sqrt(per_engine.pop('mse_gain_pp'))
    macro = per_engine.groupby(KEYS).agg(n=('n', 'sum'), mae_gain_pp=('mae_gain_pp', 'mean'),
                      rmse_gain_pp=('rmse_gain_pp', 'mean'), bias_gain_pp=('bias_gain_pp', 'mean'),
                      observation_mae_pp=('observation_mae_pp', 'mean'),
                      estimate_at_limit=('estimate_at_limit', 'mean')).reset_index()
    pd.concat([per_engine, macro.assign(engine='macro')]).to_csv(out / 'gain_metrics.csv', index=False)


def calibration_draws(p, out):
    audit = p.query('budget == 8 and covariance == "A" and method == "J2_cal"').copy()
    audit['standard_draw'] = (100 * (audit.cal_observation - audit.true_gain) - audit.cal_bias_pct) / audit.cal_sd_pct
    anchor = ['engine', 'cycle', 'gain_seed']
    span = audit.groupby(anchor).standard_draw.agg(['min', 'max'])
    assert np.max(span['max'] - span['min']) < 1e-10
    representative = audit.query('cal_sd_pct == .005 and cal_bias_pct == 0.')
    result = []
    for level, group in representative.groupby('gain_sd_pct'):
        correlation = group.standard_draw.corr(group.true_gain) if level else np.nan
        result.append(dict(gain_sd_pct=level, n_flight_seed=len(group), mean_z=group.standard_draw.mean(),
                           sd_z=group.standard_draw.std(), empirical_correlation_with_gain=correlation))
    pd.DataFrame(result).to_csv(out / 'calibration_draw_audit.csv', index=False)


def information_curves(row, out):
    cfg = PROTOCOL['information']
    fraction = cfg['recovery_fraction_of_lost_weak_direction']
    minimum = cfg['coverage_of_flights']
    row = row.copy()
    row['continuous_sd_limit_pct'] = .1 * np.sqrt((1 - fraction) / (fraction * row.gain_direction_energy))
    median_columns = ['lambda_min', 'lambda_max', 'lambda_free', 'lambda_known', 'lambda_fraction_known',
                      'lambda_lost_fraction_recovered', 'rank1_fraction_recovered', 'weak_amplification',
                      'eff_formal_sd_pp', 'flow_formal_sd_pp', 'weak_flow_loading', 'flow_sensor_weight_pp',
                      'flow_cal_bias_per_pct', 'continuous_sd_limit_pct']
    summaries = []
    threshold = []
    for (name, budget), block in row.groupby(['covariance', 'budget']):
        for sd, data in block.groupby('cal_sd_pct'):
            median = data[median_columns].median().add_suffix('_median').to_dict()
            hit = data.rank1_fraction_recovered >= fraction
            summaries.append(dict(covariance=name, budget=budget, cal_sd_pct=sd,
                                  share_flights_recovering_target=hit.mean(), **median))
        levels = [item['cal_sd_pct'] for item in summaries if item['covariance'] == name and
                  item['budget'] == budget and item['cal_sd_pct'] in SDS and
                  item['share_flights_recovering_target'] >= minimum]
        reference = block[block.cal_sd_pct.eq(0.)]
        threshold.append(dict(covariance=name, budget=budget, formal_largest_passing_grid_sd_pct=max(levels, default=None),
                              continuous_sd_limit_pct_at_80pct_flights=reference.continuous_sd_limit_pct.quantile(1-minimum)))
    pd.DataFrame(summaries).to_csv(out / 'calibration_information_curves.csv', index=False)
    pd.DataFrame(threshold).to_csv(out / 'formal_precision_threshold.csv', index=False)
    row.to_csv(out / 'information_by_flight.csv.gz', index=False, compression=GZIP)


def contrasts(pred, out):
    historical = pd.read_csv(WORK / 'b2_identifiability' / 'target_overlap_matched.csv')
    historical = historical.loc[historical.W_support]
    records = []
    for key, q in pred.query('gain_sd_pct in [0., .5]').groupby([*KEYS, 'gain_seed']):
        forecast = q.set_index(FLIGHT)[['pred_eff', 'pred_flow']]
        for target, pairs in historical.groupby('contrast'):
            dim = TARGETS.index(target)
            indices = [pd.MultiIndex.from_frame(pairs[[f'engine_{s}', f'cycle_{s}']]) for s in ('a', 'b')]
            actual = 100 * pairs[['contrast_delta_b_minus_a', 'anchor_delta_b_minus_a']].to_numpy()
            diff = (forecast.loc[indices[1]].to_numpy() - forecast.loc[indices[0]].to_numpy()) * 100
            cases = [('all', np.ones(len(diff), bool))]
            if target == 'flow':
                cases.append(('hard_1_to_4', (pairs.engine_a.le(4) & pairs.engine_b.le(4)).to_numpy()))
            for subset, mask in cases:
                errors = diff[mask, dim] - actual[mask, 0]
                anchor = diff[mask, 1-dim] - actual[mask, 1]
                records.append(dict(zip([*KEYS, 'gain_seed'], key), target=target, stratum=subset,
                    n_pairs=int(mask.sum()), directions_correct=int(np.sum(np.sign(diff[mask, dim]) == np.sign(actual[mask, 0]))),
                    contrast_mae_pp=np.abs(errors).mean(), contrast_bias_pp=errors.mean(),
                    other_target_mae_pp=np.abs(anchor).mean()))
    result = pd.DataFrame(records)
    result.to_csv(out / 'cross_target_contrasts.csv', index=False)
    return result


def decide(engine, macro, cross, out):
    primary = THRESHOLD['primary_gain_sd_pct']
    checks = []
    for budget in THRESHOLD['budgets']:
        p = macro.query('budget == @budget and gain_sd_pct == @primary and cal_bias_pct == 0. and target == "flow"')
        all_p = p.query('stratum == "all"').set_index(['method', 'covariance', 'cal_sd_pct']).mae_pp
        severe = p.query('stratum == "strong_flow"').set_index(['method', 'covariance', 'cal_sd_pct']).mae_pp
        controls = [('J2_zero','A',-1.),('J2_free','A',-1.),('J2_shrink','A',-1.),
                    ('R','none',-1.),('R_noNc','none',-1.)]
        best_uncalibrated = all_p.loc[controls].min()
        best_severe = severe.loc[controls].min()
        qualified = engine.query('budget == @budget and gain_sd_pct == @primary and cal_bias_pct == 0. and '
                                 'target == "flow" and stratum == "all"').set_index(
                                     ['method', 'covariance', 'cal_sd_pct', 'engine']).mae_pp
        pairs = cross.query('budget == @budget and gain_sd_pct == @primary and cal_bias_pct == 0. and '
                            'target == "flow" and stratum == "hard_1_to_4" and method == "J2_cal" and covariance == "A"')
        clean = macro.query('budget == @budget and gain_sd_pct == 0. and cal_bias_pct == 0. and '
                            'stratum == "all"').set_index(['method', 'covariance', 'cal_sd_pct', 'target']).mae_pp
        for sd in SDS:
            j2 = ('J2_cal','A',sd)
            ratio_uncal = all_p.loc[j2] / best_uncalibrated
            ratio_rf_cal = all_p.loc[j2] / all_p.loc[('R_cal','none',sd)]
            severe_ratio = severe.loc[j2] / best_severe
            wins = int((qualified.loc[j2] < qualified.loc[('R_noNc','none',-1.)]).sum())
            ratio_flow_clean = clean.loc[(*j2, 'flow')] / clean.loc[('J2_zero','A',-1.,'flow')]
            ratio_eff_clean = clean.loc[(*j2, 'eff')] / clean.loc[('J2_zero','A',-1.,'eff')]
            direction = pairs.loc[pairs.cal_sd_pct.eq(sd), 'directions_correct'].mean()
            rules = dict(flow_vs_uncal_pass=ratio_uncal <= THRESHOLD['flow_mae_max_ratio_vs_best_uncalibrated'],
                         flow_vs_rf_cal_pass=ratio_rf_cal <= THRESHOLD['flow_mae_max_ratio_vs_calibrated_forest'],
                         severe_pass=severe_ratio <= THRESHOLD['strong_flow_mae_max_ratio_vs_best_uncalibrated'],
                         wins_pass=wins >= THRESHOLD['min_engine_wins_vs_forest_without_nc'],
                         clean_flow_pass=ratio_flow_clean <= THRESHOLD['clean_flow_mae_max_ratio_vs_zero_j2'],
                         clean_eff_pass=ratio_eff_clean <= THRESHOLD['clean_eff_mae_max_ratio_vs_zero_j2'],
                         contrast_pass=direction >= THRESHOLD['min_mean_hard_flow_directions_of_26'])
            checks.append(dict(budget=budget, cal_sd_pct=sd, inverse_mae_pp=all_p.loc[j2],
                               best_uncalibrated_mae_pp=best_uncalibrated, calibrated_rf_mae_pp=all_p.loc[('R_cal','none',sd)],
                               ratio_vs_uncalibrated=ratio_uncal, ratio_vs_cal_rf=ratio_rf_cal, n_engine_wins=wins,
                               strong_flow_mae_pp=severe.loc[j2], strong_flow_vs_best_uncalibrated=severe_ratio,
                               ratio_flow_clean=ratio_flow_clean, ratio_eff_clean=ratio_eff_clean,
                               mean_correct_hard_directions=direction, **rules, pass_all=all(rules.values())))
    table = pd.DataFrame(checks)
    passed = table.groupby('cal_sd_pct').pass_all.all()
    deployable = passed[passed].index.to_list()
    result = dict(go_limited_phase55b=bool(deployable), largest_passing_grid_sd_pct=max(deployable, default=None),
                  passing_sd_pct=deployable, phase55b_scope='controlled Development experiment only',
                  frozen_protocol_sha256=sha256((HERE / 'protocol.json').read_bytes()).hexdigest())
    table.to_csv(out / 'empirical_precision_gates.csv', index=False)
    (out / 'phase55b_decision.json').write_text(json.dumps(result, indent=2) + '\n')
    return result


def projection(linear, out):
    results = []
    keys = ['budget','gain_sd_pct','cal_sd_pct','cal_bias_pct']
    for group, frame in linear.groupby(keys):
        for state, f in (('all', frame), ('interior', frame[~frame.limit_active]), ('active', frame[frame.limit_active])):
            if f.empty:
                continue
            e = f.actual_flow_error_pp
            t = f.linear_flow_pp
            results.append(dict(zip(keys, group), box_state=state, observations=len(f),
                                empirical_bias_pp=e.mean(), sensor_term_mean_pp=f.sensor_flow_pp.mean(),
                                calibration_term_mean_pp=f.cal_flow_pp.mean(), linear_bias_pp=t.mean(),
                                empirical_sd_pp=e.std(), linear_sd_pp=t.std(),
                                mean_abs_linear_gap_pp=(e - t).abs().mean(),
                                spearman_linear_vs_empirical=spearmanr(e,t).statistic))
    pd.DataFrame(results).to_csv(out / 'diagnostic_propagation.csv', index=False)


def information_vs_health(p, out):
    q = p.query('method == "J2_cal" and covariance == "A" and cal_bias_pct == 0. and gain_sd_pct in [0., .5]')
    q = q.assign(flow_ae=100 * (q.pred_flow - q.true_flow).abs())
    result = q.groupby(['budget','gain_sd_pct','cal_sd_pct',*FLIGHT]).flow_ae.mean().reset_index()
    info = pd.read_csv(out / 'information_by_flight.csv.gz').query('covariance == "A"')
    data = result.merge(info, on=['budget','cal_sd_pct',*FLIGHT], validate='many_to_one')
    records = []
    for key, f in data.groupby(['budget','gain_sd_pct','cal_sd_pct']):
        records.append(dict(zip(['budget','gain_sd_pct','cal_sd_pct'], key),
                            rho_formal_flow_sd_vs_AE=spearmanr(f.flow_formal_sd_pp, f.flow_ae).statistic,
                            rho_weak_amp_vs_AE=spearmanr(f.weak_amplification, f.flow_ae).statistic))
    pd.DataFrame(records).to_csv(out / 'information_vs_empirical_error.csv', index=False)


def replay(p, archive, out):
    if not archive.exists():
        archive = WORK / 'b2_thermodynamic_framework' / 'ARCHIVED_A_REPLAY.csv.gz'
    native = ['pred_eff','pred_flow']
    saved = pd.read_csv(archive, usecols=[*FLIGHT,'budget','offset_sd_pct','seed','method','weight',*native])
    saved = saved.rename(columns={'offset_sd_pct':'gain_sd_pct','seed':'gain_seed'})
    summaries = []
    for new, old, cov, weight in (
        ('J2_zero','J2','A','shrink'),('J2_free','exact_free','A','shrink'),
        ('J2_shrink','exact_regularized','A','shrink'),('R','R','none','none'),('R_noNc','R_noNc','none','none')):
        hist = saved.query('method == @old and weight == @weight')
        recent = p.query('method == @new and covariance == @cov')
        merged = recent.merge(hist, on=GAIN_KEYS, validate='one_to_one', suffixes=('', '_old'))
        if archive.name == 'predictions_by_flight.csv.gz':
            assert len(merged) == 390 * 2 * 31
        if merged.empty:
            assert new == 'J2_shrink'
            continue
        error = np.max(np.abs(merged[native].to_numpy() - merged[[f'{c}_old' for c in native]].to_numpy()))
        assert error <= (3e-7 if new in ('J2_free','J2_shrink') else 1e-10)
        summaries.append(dict(method=new, archive=archive.name, n=len(merged), max_native_gap=float(error)))
    pd.DataFrame(summaries).to_csv(out / 'historical_replay.csv', index=False)
    return summaries


def support_audit(p, out):
    limits = p[[*FLIGHT,'budget','true_eff','true_flow','outside_eff_box','outside_flow_box','inside_global_joint',
                'local_truth_support_fraction','local_W_support_fraction','minimum_eff_error_pp','minimum_flow_error_pp']].drop_duplicates()
    assert len(limits) == 780
    limits.to_csv(out / 'retrospective_target_support.csv', index=False)
    for target in TARGETS:
        assert np.all((100 * (p[f'pred_{target}'] - p[f'true_{target}']).abs() + 1e-9) >=
                      p[f'minimum_{target}_error_pp'])
    oracle = p.query('method == "J2_oracle" and gain_sd_pct == 0')
    j2 = p.query('method == "J2_zero" and gain_sd_pct == 0')
    joined = oracle.merge(j2, on=[*GAIN_KEYS,'covariance'], suffixes=('', '_zero'), validate='one_to_one')
    np.testing.assert_array_equal(joined[['pred_eff','pred_flow']], joined[['pred_eff_zero','pred_flow_zero']])


def main(args):
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    p, all_tables = join_tables(args.raw)
    archive = replay(p, args.phase51, out)
    support_audit(p, out)
    engine, macro = summaries(p, out)
    gain_metrics(p, out)
    calibration_draws(p, out)
    information_curves(all_tables['information_by_flight'], out)
    cross = contrasts(p, out)
    verdict = decide(engine, macro, cross, out)
    projection(all_tables['linear_error'], out)
    information_vs_health(p, out)
    # Store separate training-support and injection truth once instead of repeating per forecast.
    cols = list(all_tables['predictions'].columns)
    p[cols].to_csv(out / 'predictions.csv.gz', index=False, compression=GZIP)
    all_tables['gain_truth'].to_csv(out / 'gain_truth.csv.gz', index=False, compression=GZIP)
    all_tables['linear_error'].to_csv(out / 'linear_error.csv.gz', index=False, compression=GZIP)
    all_tables['solver_audit'].to_csv(out / 'solver_audit.csv', index=False)
    all_tables['fold_configuration'].to_csv(out / 'fold_configuration.csv', index=False)
    error = pd.read_csv(args.raw / 'response_replay.csv')
    error.to_csv(out / 'response_replay.csv', index=False)
    audit = dict(n_flights=390, predictions=len(p), all_predictions_finite=True, matching_calibration_draws=True,
        forecasts_respect_target_lower_bound=True, clean_oracle_matches_zero_j2=True,
        profiles_tested=len(all_tables['solver_audit']), max_independent_objective_gap=float(
            all_tables['solver_audit'].relative_objective_difference.max()),
        archived_baselines=archive, checked_inner_oof_rows=int(error.query('n_held==8320').n_held.sum()),
        math=json.loads((args.raw / 'math_audit.json').read_text()))
    (out / 'audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    print(json.dumps(verdict, indent=2))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--raw', type=Path, default=HERE / 'run_data')
    cli.add_argument('--out', type=Path, default=HERE / 'results')
    cli.add_argument('--phase51', type=Path, default=PHASE51 / 'predictions_by_flight.csv.gz')
    main(cli.parse_args())
