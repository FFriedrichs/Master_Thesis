"""Independently replay metrics and frozen interval fits from published CSVs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pandas as pd
from sklearn.ensemble import GradientBoostingRegressor

HERE = Path(__file__).resolve().parent
KEY = ['engine', 'cycle', 'budget', 'scenario', 'seed']
METRIC_KEY = ['scenario', 'budget', 'target', 'interval']
ATOL = 1e-10


def close(x, y):
    np.testing.assert_allclose(x, y, atol=ATOL, rtol=0., equal_nan=True)


def csv(path):
    return pd.read_csv(path, float_precision='round_trip')


def interval_metrics(i, p, root, level):
    j2 = p.loc[p.method.eq('J2')].set_index(KEY)
    aligned = j2.reindex(pd.MultiIndex.from_frame(i[KEY]))
    centre = np.where(i.target.eq('eff'), aligned.pred_eff, aligned.pred_flow) * 100
    truth = np.where(i.target.eq('eff'), aligned.true_eff, aligned.true_flow) * 100
    half = .5 * (i.interval_high_pp - i.interval_low_pp)
    absolute = np.abs(centre-truth)
    close(.5 * (i.interval_high_pp + i.interval_low_pp), centre)
    close(half, i.half_width_pp)
    close(absolute, i.abs_error_pp)
    np.testing.assert_array_equal(absolute <= half + 1e-12, i.covered)
    main = i.assign(check_width=2*half, check_coverage=absolute <= half+1e-12)
    table = csv(root/'interval_metrics.csv').query('stratum=="all"')
    for dims, style in ((METRIC_KEY,'pooled'), ([*METRIC_KEY,'engine'],'engine')):
        check = main.groupby(dims).agg(coverage=('check_coverage','mean'),
            mean_width_pp=('check_width','mean'),median_width_pp=('check_width','median'),n=('check_width','size'))
        names = check.columns.to_list()
        saved = table.query('grouping==@style').set_index(dims).sort_index()
        pd.testing.assert_index_equal(check.index,saved.index,exact=False)
        close(check.to_numpy(),saved[names].to_numpy())
    matched = csv(root/'retrospective_matched_widths.csv').set_index(METRIC_KEY)
    for key, group in main.groupby(METRIC_KEY):
        score = np.sort(group.abs_error_pp.to_numpy()/group.half_width_pp.to_numpy())
        scale = score[int(np.ceil(level*len(score)))-1]
        close(group.check_width.mean()*scale,matched.loc[key,'mean_width_at_matched_90_pp'])
    return len(i)


def point_metrics(p, root, severe_limit):
    observations = p.groupby(KEY).cal_observation.agg(['count','size','min','max'])
    assert (observations['count'].eq(0) | observations['count'].eq(observations['size'])).all()
    assert (observations['max']-observations['min']).dropna().le(2e-15).all()
    table = csv(root/'point_metrics.csv')
    for name in ('eff','flow'):
        signed = 100 * (p[f'pred_{name}']-p[f'true_{name}'])
        with_error = p.assign(signed=signed, absolute=signed.abs(), squared=signed.pow(2))
        for stratum, subset in (('all',with_error),
                               ('severe_flow',with_error.loc[p.true_flow.le(severe_limit)])):
            dims = ['scenario','budget','method']
            by_engine = subset.groupby([*dims,'engine']).agg(mae_pp=('absolute','mean'),
                rmse_pp=('squared','mean'),bias_pp=('signed','mean'))
            by_engine['rmse_pp'] = np.sqrt(by_engine.rmse_pp)
            for style, m in (('engine',by_engine),('macro',by_engine.groupby(dims).mean())):
                saved = table.query('target==@name and stratum==@stratum and grouping==@style')
                keys = [*dims,'engine'] if style=='engine' else dims
                saved = saved.set_index(keys).sort_index()
                pd.testing.assert_index_equal(m.index,saved.index,exact=False)
                close(m.to_numpy(),saved[m.columns].to_numpy())
    return len(table)


def replay_fits(i, root, protocol):
    src = csv(root/'diagnostic_rows.csv.gz')
    table = csv(root/'calibration_audit.csv').set_index(['outer','budget','target'])
    features = protocol['feature_contract']
    assert len(set(features))==11
    assert set(src.columns) - set(features) == {
        *KEY,'outer','role','target','abs_error_pp','signed_error_pp','severe_flow','cal_sd_pct'}
    spec = {name:value for name,value in protocol['conditional'].items() if name!='algorithm'}
    floor = protocol['calibration']['positive_scale_floor_pp']
    level = protocol['calibration']['level']

    def highest(values):
        sorted_scores = np.sort(values)
        rank = min(len(values),int(np.ceil((len(values)+1)*level)))
        return sorted_scores[rank-1]

    z90 = NormalDist().inv_cdf((1+level)/2)
    for key, group in src.groupby(['outer','budget','target']):
        outer,budget,target = key
        fit,cal,held = [group.loc[group.role.eq(role)] for role in ('fit','calibration','outer')]
        cal_engine = (outer-2)%6+1
        assert set(cal.engine)=={cal_engine} and set(held.engine)=={outer}
        assert set(fit.engine)==set(range(1,7))-{outer,cal_engine}
        assert len(fit)==1560 and len(cal)==390 and (pd.concat([fit,cal]).scenario=='primary').all()
        model = GradientBoostingRegressor(**spec).fit(fit[features],fit.abs_error_pp)
        a = max(floor,highest(fit.abs_error_pp))
        raw_b = np.maximum(floor,z90*held.formal_sd_pp.to_numpy())
        raw_c = np.maximum(floor,model.predict(held[features]))
        multipliers = [
            highest(cal.abs_error_pp/a),
            highest(cal.abs_error_pp/np.maximum(floor,z90*cal.formal_sd_pp)),
            highest(cal.abs_error_pp/np.maximum(floor,model.predict(cal[features])))]
        close(multipliers,table.loc[key,['A_multiplier','B_multiplier','C_multiplier']])
        for method, width in zip(('A_global','B_analytic','B_calibrated','C_learned'),
                (a*multipliers[0],raw_b,raw_b*multipliers[1],raw_c*multipliers[2])):
            saved = i.query('engine==@outer and budget==@budget and target==@target and interval==@method')
            saved = saved.set_index(KEY).reindex(pd.MultiIndex.from_frame(held[KEY]))
            close(width,saved.half_width_pp)
    return len(table)


def main(args):
    protocol_file = HERE/'protocol.json'
    protocol = json.loads(protocol_file.read_text())
    summary = json.loads((args.results/'verification.json').read_text())
    assert sha256(protocol_file.read_bytes()).hexdigest()==summary['protocol_sha256']
    i,p = [csv(args.results/(name+'.csv.gz')) for name in ('interval_predictions','point_predictions')]
    metrics = dict(
        interval_predictions=interval_metrics(i,p,args.results,protocol['calibration']['level']),
        point_metric_rows=point_metrics(p,args.results,protocol['strong_flow_limit']),
        conditional_fits=replay_fits(i,args.results,protocol),
        numeric_absolute_tolerance=ATOL,
    )
    if args.replay is not None:
        second_points = csv(args.replay/'point_predictions.csv.gz')
        pd.testing.assert_frame_equal(second_points,p,rtol=0.,atol=ATOL)
        extra = csv(args.replay/'interval_predictions.csv.gz')
        pd.testing.assert_frame_equal(extra,i,rtol=0.,atol=ATOL)
        metrics['reproduced_without_optional_inner_archive'] = True
    payload = json.dumps(metrics,indent=2)+'\n'
    if args.record:
        args.record.write_text(payload)
    print(payload,end='')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=HERE/'results')
    parser.add_argument('--replay',type=Path)
    parser.add_argument('--record',type=Path)
    main(parser.parse_args())
