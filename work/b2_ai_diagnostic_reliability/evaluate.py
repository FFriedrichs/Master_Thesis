"""Measure fixed-model interval and point performance and apply the predeclared gates."""
import argparse
import json
from pathlib import Path
import shutil

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from diagnostic_data import FEATURES,GZIP,HERE,P55A,PROTOCOL,SEVERE
from run_phase56a import FROZEN,KEY,METHODS

GROUP = ['scenario','budget','target','interval']
GATES = PROTOCOL['go']
PRIMARY = PROTOCOL['primary']['name']
BOOT = PROTOCOL['cluster_bootstrap']


def rho(x,y):
    if x.nunique()<2 or y.nunique()<2:
        return np.nan
    return float(spearmanr(x,y).statistic)


def describe(groups):
    result = []
    for key,p in groups:
        result.append(dict(group=key,n=len(p),flights=p[['engine','cycle']].drop_duplicates().shape[0],
            n_engines=p.engine.nunique(),coverage=p.covered.mean(),mean_width_pp=2*p.half_width_pp.mean(),
            median_width_pp=2*p.half_width_pp.median(),error_mae_pp=p.abs_error_pp.mean(),
            risk_error_spearman=rho(p.half_width_pp,p.abs_error_pp)))
    return result


def group_results(p, output):
    rows = []
    for stratum, selected in (
        ('all',p),('severe_flow',p[p.severe_flow]),('outside_true_target_box',p[p.outside_true_target_box]),
        ('inside_true_target_box',p[~p.outside_true_target_box]),
        ('observed_W_unsupported',p[p.fraction_W_unsupported.gt(0)]),
        ('observed_W_all_supported',p[p.fraction_W_unsupported.eq(0)]),
        ('weak_true_local_health_support',p[p.local_truth_support_fraction.lt(.75)]),
        ('estimated_target_at_bound',p[p.target_at_bound.eq(1)]),
        ('estimated_target_interior',p[p.target_at_bound.eq(0)]),
    ):
        for style, cols in (('pooled',GROUP),('engine',[*GROUP,'engine'])):
            for d in describe(selected.groupby(cols)):
                key = d.pop('group')
                rows.append(dict(zip(cols,key),grouping=style,stratum=stratum,**d))
    q = pd.DataFrame(rows)
    q.to_csv(output/'interval_metrics.csv',index=False)
    return q


def matched_widths(p,output):
    rows = []
    for key,f in p.groupby(GROUP):
        raw = f.half_width_pp.to_numpy()
        absolute = f.abs_error_pp.to_numpy()
        scores = absolute / raw
        rank = int(np.ceil(PROTOCOL['calibration']['level']*len(f)))
        multiplier = float(np.partition(scores,rank-1)[rank-1])
        half = raw*multiplier
        rows.append(dict(zip(GROUP,key),observed_coverage=f.covered.mean(),
                         achieved_matched_coverage=np.mean(absolute<=half+1e-12),
                         retrospective_multiplier=multiplier,
                         mean_width_at_matched_90_pp=2*half.mean(),median_width_at_matched_90_pp=2*np.median(half)))
    tab = pd.DataFrame(rows)
    tab.to_csv(output/'retrospective_matched_widths.csv',index=False)
    return tab


def check_decision(metric, matched, output):
    pool = metric.query('scenario==@PRIMARY and stratum=="all"')
    rows = []
    for (budget,target),group in pool.groupby(['budget','target']):
        a = group[group.grouping.eq('pooled')].set_index('interval')
        b = group[group.grouping.eq('engine')].pivot(index='engine',columns='interval',values='coverage')
        m = matched.query('scenario==@PRIMARY and budget==@budget and target==@target').set_index('interval')
        cov, width = a.loc['C_learned',['coverage','mean_width_pp']]
        global_cov, global_width = a.loc['A_global',['coverage','mean_width_pp']]
        ratio = width/global_width
        matched_ratio = m.loc['C_learned','mean_width_at_matched_90_pp']/m.loc['A_global','mean_width_at_matched_90_pp']
        smallest_diff = (b.C_learned-b.A_global).min()
        checks = dict(coverage_pass=bool(cov>=GATES['minimum_aggregate_coverage']),
            observed_width_pass=bool(ratio<=GATES['maximum_width_ratio_vs_A']),
            matched_width_pass=bool(matched_ratio<=GATES['maximum_matched_width_ratio_vs_A']),
            engine_pass=bool(smallest_diff>=-GATES['maximum_engine_coverage_drop_vs_A']-1e-12))
        rows.append(dict(budget=int(budget),target=target,coverage=float(cov),coverage_global=float(global_cov),
            width_ratio_vs_global=float(ratio),matched_width_ratio_vs_global=float(matched_ratio),
            worst_engine_coverage_difference=float(smallest_diff),**checks,passed=all(checks.values())))
    gates = pd.DataFrame(rows)
    gates.to_csv(output/'decision_gates.csv',index=False)
    outcome = dict(go=bool(gates.passed.all()),details=rows,protocol_sha256=FROZEN)
    (output/'decision.json').write_text(json.dumps(outcome,indent=2)+'\n')
    return outcome


def point_metrics(d,out):
    all_metrics = []
    for target in ['eff','flow']:
        err = 100*(d['pred_'+target]-d['true_'+target])
        rows = d.assign(err=err,ae=err.abs(),sq=err**2)
        for name,p in (('all',rows),('severe_flow',rows[rows.true_flow<=SEVERE])):
            keys = ['scenario','budget','method']
            values = p.groupby([*keys,'engine']).agg(n=('err','size'),flights=('cycle','nunique'),
                    mae_pp=('ae','mean'),mse_pp=('sq','mean'),bias_pp=('err','mean')).reset_index()
            values['rmse_pp'] = np.sqrt(values.pop('mse_pp'))
            grouped = values.groupby(keys).agg(n=('n','sum'),flights=('flights','sum'),engines=('engine','nunique'),
                   mae_pp=('mae_pp','mean'),rmse_pp=('rmse_pp','mean'),bias_pp=('bias_pp','mean')).reset_index()
            all_metrics.extend([values.assign(target=target,stratum=name,grouping='engine'),
                                grouped.assign(target=target,stratum=name,grouping='macro')])
    pd.concat(all_metrics,ignore_index=True).to_csv(out/'point_metrics.csv',index=False)


def risk_coverage(data,out):
    records = []
    # The global baseline is tied within an engine. Curves are confined to B and C.
    x = data.query('scenario==@PRIMARY and interval in ["B_calibrated","C_learned"]')
    for key,p in x.groupby(GROUP):
        risk = p.half_width_pp.to_numpy()
        scores = p.abs_error_pp.to_numpy()
        order = np.argsort(risk,kind='stable')
        r,y = risk[order],scores[order]
        for share in (.1,.2,.3,.4,.5,.6,.7,.8,.9,1.):
            k = int(np.ceil(share*len(y)))
            cut = r[k-1]
            below, tied = r<cut,r==cut
            # At the cutoff retain a deterministic fraction of the tied group in expectation.
            weighted = (y[below].sum() + (k-below.sum())*y[tied].mean())/k
            records.append(dict(zip(GROUP,key),retained_fraction=k/len(y),risk_mae_pp=weighted,
                                unselected_all_mae_pp=y.mean()))
    pd.DataFrame(records).to_csv(out/'risk_coverage.csv',index=False)


def engine_bootstrap(metrics,out):
    result = []
    rng = np.random.default_rng(BOOT['seed'])
    indices = rng.integers(0,6,size=(BOOT['n'],6))
    focus = metrics.query('grouping=="engine" and stratum=="all" and scenario==@PRIMARY')
    for (budget,target),p in focus.groupby(['budget','target']):
        cov = p.pivot(index='engine',columns='interval',values='coverage')
        width = p.pivot(index='engine',columns='interval',values='mean_width_pp')
        for meth in METHODS:
            c = cov[meth].to_numpy()
            w = width[meth].to_numpy()
            a = cov.A_global.to_numpy()
            aw = width.A_global.to_numpy()
            cov_q = np.quantile(c[indices].mean(axis=1),[.025,.975])
            diff_q = np.quantile((c-a)[indices].mean(axis=1),[.025,.975])
            width_q = np.quantile(w[indices].mean(axis=1)/aw[indices].mean(axis=1),[.025,.975])
            result.append(dict(budget=budget,target=target,interval=meth,engines=6,
                coverage=c.mean(),coverage_min_engine=c.min(),coverage_max_engine=c.max(),
                cluster_coverage_p025=cov_q[0],cluster_coverage_p975=cov_q[1],
                paired_coverage_difference=c.mean()-a.mean(),cluster_difference_p025=diff_q[0],
                cluster_difference_p975=diff_q[1],paired_width_ratio=w.mean()/aw.mean(),
                cluster_width_ratio_p025=width_q[0],cluster_width_ratio_p975=width_q[1]))
    pd.DataFrame(result).to_csv(out/'six_engine_bootstrap.csv',index=False)


def associations(p,out):
    chosen = p[p.interval.eq('C_learned')]
    records = []
    for key,group in chosen.groupby(['scenario','budget','target']):
        for feature in FEATURES:
            within = [rho(f[feature],f.abs_error_pp) for _,f in group.groupby('engine')]
            valid = np.array(within)[np.isfinite(within)]
            records.append(dict(zip(['scenario','budget','target'],key),feature=feature,
                pooled_spearman=rho(group[feature],group.abs_error_pp),
                median_within_engine_spearman=float(np.median(valid)) if len(valid) else np.nan,
                variation_in_n_engines=len(valid)))
    pd.DataFrame(records).to_csv(out/'diagnostic_associations.csv',index=False)


def assemble(raw,out):
    data = pd.read_csv(raw/'intervals.csv.gz')
    points = pd.read_csv(raw/'point_predictions.csv.gz')
    past = pd.read_csv(P55A/'retrospective_target_support.csv')
    data = data.merge(points[points.method.eq('J2')][[*KEY,'pred_eff','pred_flow']],on=KEY,validate='many_to_one')
    data = data.merge(past[['engine','cycle','budget','outside_eff_box','outside_flow_box',
                            'local_truth_support_fraction']],on=['engine','cycle','budget'],validate='many_to_one')
    data['outside_true_target_box'] = np.where(data.target.eq('eff'),data.outside_eff_box,data.outside_flow_box)
    centre = 100*np.where(data.target.eq('eff'),data.pred_eff,data.pred_flow)
    data['interval_low_pp'] = centre-data.half_width_pp
    data['interval_high_pp'] = centre+data.half_width_pp
    assert data.half_width_pp.ge(0).all() and np.isfinite(data.half_width_pp).all()
    assert not data.duplicated([*KEY,'target','interval']).any()
    assert data[data.scenario.eq(PRIMARY)].groupby(['budget','target','interval']).size().eq(390*6).all()
    assert data.groupby([*KEY,'target']).interval.nunique().eq(len(METHODS)).all()
    assert (data.abs_error_pp.le(data.half_width_pp+1e-12)==data.covered).all()
    data.to_csv(out/'interval_predictions.csv.gz',index=False,compression=GZIP)
    return data,points


def leakage_audit(raw,out):
    q = pd.read_csv(raw/'split_topology.csv')
    assert len(q)==6*(4*3+4+5)
    for r in q.itertuples():
        p = set(map(int,r.point_fit_engines.split('|')))
        co = set(map(int,r.covariance_fit_engines.split('|')))
        assert r.outer not in p and r.scored_engine not in p
        assert co == p-{r.covariance_scored_engine}
        if r.role in ('fit','calibration'):
            assert ((r.outer-2)%6+1) not in p
    audit = pd.read_csv(raw/'calibration_audit.csv')
    assert (audit.outer!=audit.cal).all()
    assert len(audit)==24 and audit.n_calibrate.eq(390).all()
    replay = pd.read_csv(raw/'point_replay.csv')
    assert len(replay)==96 and replay.max_replay_health_gap.max()<3e-7
    return dict(protocol_sha256=FROZEN,point_covariance_split_rows=len(q),calibration_rows=len(audit),
        higher_order_quantile_rows=sorted(audit.calibration_rank.unique().tolist()),
        n_outer_archived_J2_profile_checks=int(replay.n.sum()),
        max_archived_J2_health_gap=float(replay.max_replay_health_gap.max()),
        max_archived_J2_gain_gap=float(replay.max_replay_gain_gap.max()),
        feature_whitelist=list(FEATURES),target_support_used_only_after_prediction=True)


def main(args):
    out=args.out
    out.mkdir(exist_ok=True,parents=True)
    data,points=assemble(args.raw,out)
    summary=group_results(data,out)
    matched=matched_widths(data,out)
    point_metrics(points,out)
    risk_coverage(data,out)
    engine_bootstrap(summary,out)
    associations(data,out)
    verdict=check_decision(summary,matched,out)
    audit=leakage_audit(args.raw,out)
    audit.update(n_interval_rows=len(data),n_point_predictions=len(points))
    (out/'verification.json').write_text(json.dumps(audit,indent=2)+'\n')
    for name in ('point_predictions.csv.gz','diagnostic_rows.csv.gz','split_topology.csv',
                 'calibration_audit.csv','point_replay.csv','historical_fit_replay.csv','run_audit.json'):
        shutil.copyfile(args.raw/name,out/name)
    importance = pd.concat([pd.read_csv(x) for x in sorted(args.raw.glob('importance_*.csv'))])
    importance.to_csv(out/'model_feature_importance.csv',index=False)
    print(json.dumps(verdict,indent=2))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--raw',type=Path,default=HERE/'run_data')
    cli.add_argument('--out',type=Path,default=HERE/'results')
    main(cli.parse_args())
