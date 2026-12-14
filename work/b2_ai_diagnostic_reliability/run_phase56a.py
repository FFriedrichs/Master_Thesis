"""Fixed nested calibration of inference-time J2 absolute-error intervals."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from sklearn.ensemble import GradientBoostingRegressor

from diagnostic_data import (ARCHIVE,BUDGETS,ENGINES,FEATURES,GZIP,HERE,P54A,P55A,P55B,PROTOCOL,
                             SCENARIO_SET,TARGETS,Z90,Data,nn_from_archive,science_split,scope_predictions)

FROZEN = 'fe2db22c606e92c6446e92dd921e17846a449740b264b56d2b2794832ad29ea1'
CALIBRATION = PROTOCOL['calibration']
FLOOR = CALIBRATION['positive_scale_floor_pp']
LEVEL = CALIBRATION['level']
CONDITIONAL_PARAMS = {key: value for key, value in PROTOCOL['conditional'].items() if key != 'algorithm'}
KEY = ['engine','cycle','budget','scenario','seed']
METHODS = ('A_global','B_analytic','B_calibrated','C_learned')


def archive_points():
    common = ['engine','cycle','budget','pred_eff','pred_flow']
    use = [*common,'method','covariance','gain_sd_pct','gain_seed','cal_sd_pct','cal_bias_pct',
           'cal_observation','estimated_gain']
    existing = pd.read_csv(P55A/'predictions.csv.gz',usecols=use,float_precision='round_trip')
    exist_nn = pd.read_csv(P55B/'predictions.csv.gz',float_precision='round_trip')
    control = pd.read_csv(P54A/'predictions.csv.gz',float_precision='round_trip')
    points = []
    for case in SCENARIO_SET:
        if case.mode=='calibrated':
            query = existing[(existing.gain_sd_pct==case.gain_sd)&(existing.cal_sd_pct==case.cal_sd)&
                (existing.cal_bias_pct==case.cal_bias)&((existing.covariance.eq('A')&existing.method.eq('J2_cal'))|
                                                       (existing.method.eq('R_cal')&existing.covariance.eq('none')))]
            points.append(query[[*common,'method','gain_seed','estimated_gain','cal_observation']].rename(
                columns={'gain_seed':'seed','estimated_gain':'gain_hat'}).assign(scenario=case.name))
            if case.cal_sd==.01:
                p = exist_nn[(exist_nn.method=='NN_sensor')&(exist_nn.gain_sd_pct==case.gain_sd)&
                             (exist_nn.cal_bias_pct==case.cal_bias)]
                points.append(p[[*common,'method','gain_seed','gain_hat','cal_observation']].rename(
                    columns={'gain_seed':'seed'}).assign(scenario=case.name))
        else:
            mode = 'full' if case.mode=='free' else 'missing'
            method = 'free' if case.mode=='free' else 'missing'
            level = .5 if case.mode=='free' else 0.
            p = control[(control['mode']==mode)&(control.level_pct==level)&
                    ((control.covariance.eq('A')&control.estimator.eq(method))|
                     (control.estimator.eq('R_noNc') if mode=='missing' else control.estimator.eq('R')))]
            points.append(p[[*common,'estimator','seed','estimated_gain']].rename(
                columns={'estimator':'method','estimated_gain':'gain_hat'}).assign(
                    scenario=case.name,cal_observation=np.nan))
    data = pd.concat(points,ignore_index=True)
    data['method'] = data.method.replace({'J2_cal':'J2','free':'J2','missing':'J2'})
    assert not data.duplicated([*KEY,'method']).any()
    return data


def order_quantile(values):
    val = np.asarray(values)
    rank = min(len(val),int(np.ceil((len(val)+1)*LEVEL)))
    assert np.isfinite(val).all() and len(val)>0
    return float(np.partition(val,rank-1)[rank-1])


def intervals(train,cal,test,split,calibration_audit,out):
    predictions = []
    for budget in BUDGETS:
        for target in TARGETS:
            keep = lambda data: data[(data.budget==budget)&(data.target==target)]
            tr, ca, te = map(keep,(train,cal,test))
            assert len(tr)==4*65*6 and len(ca)==65*6
            assert tr.scenario.eq('primary').all() and ca.scenario.eq('primary').all()
            assert set(tr.engine)==set(split['fit']) and set(ca.engine)=={split['cal']}
            assert set(te.engine)=={split['outer']}
            assert all(np.isfinite(d.loc[:,FEATURES]).all().all() for d in (tr,ca,te))
            model = GradientBoostingRegressor(**CONDITIONAL_PARAMS).fit(tr.loc[:,FEATURES],tr.abs_error_pp)
            global_raw = order_quantile(tr.abs_error_pp)
            b = lambda f: np.maximum(Z90*f.formal_sd_pp.to_numpy(),FLOOR)
            c = lambda f: np.maximum(model.predict(f.loc[:,FEATURES]),FLOOR)
            learned_cal = c(ca)
            learned_test = c(te)
            audit_residual = ca.abs_error_pp.to_numpy()
            scale_a = order_quantile(audit_residual / max(global_raw,FLOOR))
            scale_b = order_quantile(audit_residual / b(ca))
            scale_c = order_quantile(audit_residual / learned_cal)
            calibration_audit.append(dict(outer=split['outer'],cal=split['cal'],target=target,budget=budget,
                n_train=len(tr),n_calibrate=len(ca),n_calibration_flights=ca.cycle.nunique(),
                calibration_rank=int(np.ceil((len(ca)+1)*LEVEL)),global_raw_pp=global_raw,
                A_multiplier=scale_a,B_multiplier=scale_b,C_multiplier=scale_c,
                A_cal_coverage=float(np.mean(audit_residual<=max(global_raw,FLOOR)*scale_a+1e-12)),
                B_cal_coverage=float(np.mean(audit_residual<=b(ca)*scale_b+1e-12)),
                C_cal_coverage=float(np.mean(audit_residual<=learned_cal*scale_c+1e-12))))
            intervals_pp = (np.full(len(te),max(global_raw,FLOOR)*scale_a),b(te),
                            b(te)*scale_b,learned_test*scale_c)
            for name, half in zip(METHODS,intervals_pp):
                predictions.append(te.assign(interval=name,half_width_pp=half,covered=te.abs_error_pp<=half+1e-12))
            importances = pd.DataFrame({'feature':list(FEATURES),'importance':model.feature_importances_})
            importances.assign(outer=split['outer'],target=target,budget=budget).to_csv(
                out/f'importance_{split["outer"]}_{budget}_{target}.csv',index=False)
    return pd.concat(predictions,ignore_index=True)


def joined_points(base,reproduced,new_nn):
    targets = reproduced[[*KEY,'true_eff','true_flow']]
    match = reproduced[[*KEY,'cal_observation']].rename(columns={'cal_observation':'replayed_cal'})
    data = pd.concat([base,new_nn[base.columns.drop('gain_hat').intersection(new_nn.columns)]],ignore_index=True)
    nn_rows = data.method.eq('NN_sensor') & data.scenario.isin(['sd_0025','sd_005'])
    assert int(nn_rows.sum())==390*2*6*2
    data = data.drop(columns=['true_eff','true_flow','outer'],errors='ignore').merge(targets,on=KEY,validate='many_to_one')
    paired = data.merge(match,on=KEY,validate='many_to_one')
    np.testing.assert_allclose(paired.cal_observation,paired.replayed_cal,atol=2e-15,rtol=0.)
    assert not paired.duplicated([*KEY,'method']).any()
    return paired.drop(columns='replayed_cal')


def main(args):
    assert sha256((HERE/'protocol.json').read_bytes()).hexdigest()==FROZEN
    out = args.out
    out.mkdir(exist_ok=True,parents=True)
    data = Data(args.h5,args.inner_archive)
    baseline = archive_points()
    lookup = baseline[baseline.method.eq('J2')].set_index(KEY).sort_index()
    topology, scales, replay, all_intervals, diagnostic, points, new_nn = [],[],[],[],[],[],[]
    for outer in ENGINES:
        begin = perf_counter()
        outer = int(outer)
        risk,cal = science_split(outer)
        train = []
        for inner in risk:
            _, features, _ = scope_predictions(data,outer,inner,(outer,cal,inner),'fit',SCENARIO_SET[:1],topology)
            train.append(features)
        _, calibration, _ = scope_predictions(data,outer,cal,(outer,cal),'calibration',SCENARIO_SET[:1],topology)
        point, test, nn = scope_predictions(data,outer,outer,(outer,),'outer',SCENARIO_SET,topology,
                                          nn_from_archive(outer),lookup,replay)
        train = pd.concat(train,ignore_index=True)
        predictions = intervals(train,calibration,test,dict(outer=outer,cal=cal,fit=risk),scales,out)
        all_intervals.append(predictions)
        diagnostic.extend((train,calibration,test))
        points.append(point)
        new_nn.append(nn)
        print(f'Engine {outer}: {len(predictions)} Intervalle in {perf_counter()-begin:.1f} s',flush=True)

    p = joined_points(baseline,pd.concat(points),pd.concat(new_nn))
    for name,table in (('intervals',pd.concat(all_intervals)),('diagnostic_rows',pd.concat(diagnostic)),
                      ('point_predictions',p),('split_topology',pd.DataFrame(topology)),
                      ('calibration_audit',pd.DataFrame(scales)),('point_replay',pd.DataFrame(replay)),
                      ('historical_fit_replay',pd.DataFrame(data.audit))):
        zipped = name in ('intervals','diagnostic_rows','point_predictions')
        file = out/(name+('.csv.gz' if zipped else '.csv'))
        table.to_csv(file,index=False,compression=GZIP if zipped else None)
    ledger = dict(protocol_sha256=FROZEN,feature_columns=list(FEATURES),
                  fitted_regressor_models=6*2*2,
                  prior_models_refit='Ridge and Healthy Reference only for generating honest inner labels and reconstructing local diagnostic geometry')
    (out/'run_audit.json').write_text(json.dumps(ledger,indent=2)+'\n')


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--h5',type=Path,required=True)
    cli.add_argument('--inner-archive',type=Path,default=ARCHIVE)
    cli.add_argument('--out',type=Path,default=HERE/'run_data')
    main(cli.parse_args())
