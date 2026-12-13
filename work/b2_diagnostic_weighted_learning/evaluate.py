"""Audit the fixed comparison and calculate the predeclared Phase 5.5b decision."""
import argparse
import json
from pathlib import Path
import shutil

import numpy as np
import pandas as pd

from diagnostic_training import HERE, PROTOCOL, WORK
from run_phase55b import CASES, GZIP, PROTOCOL_HASH, REFERENCE

METHODS = ['J2_cal','R_cal','NN_sensor','NN_diagnostic']
FLIGHT = ['engine','cycle']
INDEX = ['budget','gain_sd_pct','cal_bias_pct','method']
GO = PROTOCOL['go']
PRIMARY = GO['primary_gain_sd_pct']


def metrics(data,out):
    result = []
    for target in ('eff','flow'):
        signed = 100*(data[f'pred_{target}']-data[f'true_{target}'])
        frame = data.assign(error=signed,abs_error=signed.abs(),sq=signed**2,
                            bound=data[f'bound_{target}'].astype(float))
        for stratum, selected in (('all',frame),('severe_flow',frame[frame.true_flow<=GO['severe_flow_limit']])):
            engine = selected.groupby([*INDEX,'engine']).agg(
                n=('error','size'), n_flights=('cycle','nunique'),mae_pp=('abs_error','mean'),
                mse_pp=('sq','mean'), bias_pp=('error','mean'),bound_target=('bound','mean'),
                bound_any=('bound_any','mean'),gain_bound=('gain_bound','mean')).reset_index()
            engine['rmse_pp'] = np.sqrt(engine.pop('mse_pp'))
            macro = engine.groupby(INDEX).agg(n=('n','sum'),n_flights=('n_flights','sum'),
                mae_pp=('mae_pp','mean'),rmse_pp=('rmse_pp','mean'),bias_pp=('bias_pp','mean'),
                bound_target=('bound_target','mean'),bound_any=('bound_any','mean'),gain_bound=('gain_bound','mean')).reset_index()
            result.extend((engine.assign(target=target,stratum=stratum,aggregation='engine'),
                           macro.assign(target=target,stratum=stratum,aggregation='macro')))
    combined = pd.concat(result,ignore_index=True)
    combined.to_csv(out/'health_metrics.csv',index=False)
    return combined


def estimates(data,out):
    error = 100*(data.gain_hat-data.true_gain)
    d = data.assign(err=error,ae=error.abs(),sq=error**2)
    result = d.groupby([*INDEX,'engine']).agg(mae_gain_pp=('ae','mean'),mse_gain=('sq','mean'),
                                             bias_gain_pp=('err','mean'),gain_bound=('gain_bound','mean')).reset_index()
    result['rmse_gain_pp'] = np.sqrt(result.pop('mse_gain'))
    macro = result.groupby(INDEX)[['mae_gain_pp','rmse_gain_pp','bias_gain_pp','gain_bound']].mean().reset_index()
    pd.concat([result.assign(aggregation='engine'),macro.assign(aggregation='macro')],ignore_index=True).to_csv(
        out/'gain_metrics.csv',index=False)


def historical_contrasts(data,out):
    scheme = pd.read_csv(WORK/'b2_identifiability'/'target_overlap_matched.csv')
    subset = scheme[scheme.W_support & scheme.contrast.eq('flow')]
    hard = (subset.engine_a<=4)&(subset.engine_b<=4)
    assert len(subset)==689 and int(hard.sum())==26
    lhs = pd.MultiIndex.from_frame(subset[['engine_a','cycle_a']])
    rhs = pd.MultiIndex.from_frame(subset[['engine_b','cycle_b']])
    true = 100*subset.contrast_delta_b_minus_a.to_numpy()
    anchor = 100*subset.anchor_delta_b_minus_a.to_numpy()
    records = []
    for key, block in data.groupby([*INDEX,'gain_seed']):
        values = block.set_index(FLIGHT)[['pred_eff','pred_flow']]
        delta = 100*(values.loc[rhs].to_numpy()-values.loc[lhs].to_numpy())
        for stratum, mask in [('all', np.ones(len(hard),bool)),('difficult',hard.to_numpy())]:
            err, other = (delta[:,1]-true)[mask], (delta[:,0]-anchor)[mask]
            directions = np.sign(delta[:,1][mask]) == np.sign(true[mask])
            records.append(dict(zip([*INDEX,'gain_seed'],key), stratum=stratum,n=int(mask.sum()),
                directions_correct=int(directions.sum()), contrast_mae_pp=np.abs(err).mean(),
                contrast_bias_pp=err.mean(), efficiency_anchor_mae_pp=np.abs(other).mean()))
    votes = pd.DataFrame(records)
    votes.to_csv(out/'historical_contrasts.csv',index=False)
    return votes


def differences(table,out):
    d = table[table.aggregation.eq('engine')]
    metric = ['mae_pp','rmse_pp','bias_pp']
    keys = ['budget','gain_sd_pct','cal_bias_pct','engine','stratum','target']
    joined = d.set_index([*keys,'method'])[metric]
    weighted = joined.xs('NN_diagnostic',level='method')
    records = []
    for baseline in ('J2_cal','NN_sensor','R_cal'):
        control = joined.xs(baseline,level='method')
        delta = (weighted-control).add_prefix('delta_')
        delta['relative_mae_change'] = (weighted.mae_pp / control.mae_pp)-1
        records.append(delta.reset_index().assign(against=baseline))
    pd.concat(records,ignore_index=True).to_csv(out/'paired_engine_changes.csv',index=False)


def decision(results, raw, diagnostics, out):
    subset = results[(results.gain_sd_pct==PRIMARY)&(results.cal_bias_pct==GO['primary_cal_bias_pct'])]
    gates = []
    for budget in (8,64):
        group = subset[subset.budget.eq(budget)]
        macro = group[group.aggregation.eq('macro')].set_index(['target','stratum','method']).mae_pp
        flows = macro.loc[('flow','all')]
        eff = macro.loc[('eff','all')]
        severe = macro.loc[('flow','severe_flow')]
        by_engine = group.query('aggregation=="engine" and target=="flow" and stratum=="all"').pivot(
            index='engine',columns='method',values='mae_pp')
        wins = int((by_engine.NN_diagnostic < by_engine.J2_cal).sum())
        vs_neural = flows.NN_diagnostic/flows.NN_sensor
        vs_j2 = flows.NN_diagnostic/flows.J2_cal
        eff_ratio = eff.NN_diagnostic/eff.J2_cal
        severe_ratio_j2 = severe.NN_diagnostic/severe.J2_cal
        severe_ratio_nn = severe.NN_diagnostic/severe.NN_sensor
        issues = int((~diagnostics.query('budget==@budget and method in ["NN_sensor","NN_diagnostic"]').rank_ok).sum())
        checks = dict(flow_beats_neural=bool(vs_neural < GO['flow_ratio_vs_neural_sensor_max_exclusive']),
            flow_beats_J2_by_5pct=bool(vs_j2 <= GO['flow_ratio_vs_J2_max']),
            min_four_engine_wins=bool(wins >= GO['min_engine_wins_vs_J2']),
            efficiency_within_5pct=bool(eff_ratio <= GO['efficiency_ratio_vs_J2_max']),
            severe_within_5pct=bool(max(severe_ratio_j2,severe_ratio_nn) <= GO['severe_flow_ratio_vs_J2_and_sensor_max']),
            numerical_ok=issues==0 and np.isfinite(raw[['pred_eff','pred_flow','gain_hat']]).all().all())
        row = dict(budget=budget,flow_ratio_vs_neural=vs_neural,flow_ratio_vs_J2=vs_j2,
                   efficiency_ratio_vs_J2=eff_ratio,n_engine_wins_vs_J2=wins,
                   severe_flow_ratio_vs_J2=severe_ratio_j2,severe_flow_ratio_vs_neural=severe_ratio_nn,
                   n_neural_rank_failures=issues,**checks,passed=all(checks.values()))
        gates.append(row)
    data = pd.DataFrame(gates)
    data.to_csv(out/'ai_success_gates.csv',index=False)
    result = dict(go=bool(data.passed.all()), budget_results=data.to_dict('records'),protocol_sha256=PROTOCOL_HASH)
    (out/'decision.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def main(args):
    out = args.out
    out.mkdir(exist_ok=True,parents=True)
    folds = [args.raw/f'engine_{e}' for e in range(1,7)]
    results = {file.name.split('.')[0]:pd.concat([pd.read_csv(x/file.name) for x in folds],ignore_index=True)
               for file in sorted(folds[0].glob('*.csv*'))}
    p = results['predictions']
    assert len(p)==390*2*21*4 and set(p.method)==set(METHODS)
    assert not p.duplicated([*FLIGHT,'budget','method',*CASES]).any()
    assert p.groupby([*FLIGHT,'budget',*CASES]).cal_observation.nunique().eq(1).all()
    assert p.groupby([*INDEX,'gain_seed']).size().eq(390).all()
    assert np.isfinite(p[['pred_eff','pred_flow','gain_hat']]).all().all()
    audit = results['operator_audit']
    assert len(audit)==60 and len(results['preflight'])==30 and len(results['solver_audit'])==72
    for row in audit.itertuples():
        assert all(int(x) not in (row.outer_engine,row.operator_held_engine) for x in row.train_engines.split('|'))
    assert results['training_trace'].query('epoch==60').updates.nunique()==1
    assert len(results['training_trace'].query('epoch==60'))==12
    archived = pd.read_csv(REFERENCE/'empirical_precision_gates.csv')
    assert archived.query('cal_sd_pct==.01').pass_all.all()
    archived.to_csv(out/'phase55a_calibration_gates.csv',index=False)
    table = metrics(p,out)
    contrasts = historical_contrasts(p,out)
    differences(table,out)
    estimates(p,out)
    verdict = decision(table,p,results['forward_by_flight'],out)
    forward = results['forward_by_flight']
    by_flight = forward.assign(
        diag_abs_eff=forward.projected_error_eff.abs(), diag_abs_flow=forward.projected_error_flow.abs())
    by_flight.groupby(['budget','method']).agg(
        mean_sensor_rmse=('forward_sensor_rmse','mean'), mean_diag_abs_eff=('diag_abs_eff','mean'),
        mean_diag_abs_flow=('diag_abs_flow','mean'), median_condition=('condition','median'),
        median_flow_cosine=('flow_column_cosine_to_ridge','median'),
        min_singular=('min_singular','min')).to_csv(out/'forward_summary.csv')
    for name,q in results.items():
        comp = GZIP if name=='predictions' else None
        suffix = 'csv.gz' if comp else 'csv'
        q.to_csv(out/f'{name}.{suffix}',index=False,compression=comp)
    for e in range(1,7):
        name=f'checkpoint_engine_{e}.json'
        shutil.copyfile(args.raw/name,out/name)
    shutil.copyfile(args.raw/'nested_fit_audit.csv',out/'nested_fit_audit.csv')
    replay = results['archive_replay']
    technical = dict(predictions=len(p), independent_solver_checks=len(results['solver_audit']),
        max_solver_objective_gap=float(results['solver_audit'].objective_gap.max()),
        archived_J2_replays=int(replay.n_comparisons.sum()),
        max_archived_J2_native_gap=float(replay.largest_J2_native_gap.max()),
        archived_forest_predictions=int((p.method=='R_cal').sum()), fixed_operator_blocks=len(audit),
        maximum_operator_SVD_check=float(audit.max_svd_replay_diff.max()),
        maximum_training_directional_gradient_gap=float(results['preflight'].directional_derivative_check.max()),
        n_outer_folds=6,n_inner_scopes=30, matched_calibration=True)
    (out/'verification.json').write_text(json.dumps(technical,indent=2)+'\n')
    print(json.dumps(verdict,indent=2))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--raw',type=Path,default=HERE/'run_data')
    cli.add_argument('--out',type=Path,default=HERE/'results')
    main(cli.parse_args())
