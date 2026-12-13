"""Reproduce the two fixed neural losses on the historical DS05 Development design."""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd

from diagnostic_training import (BUDGETS, CAL, HERE, NETWORK, PROTOCOL, TAU, WORK, a_whitener,
                                 fitted_operator, preflight, train, training_design)
from calibration import calibrated, check_profile
from models import ARCHIVE, ENGINES, FULL, NC, OFFSET_SCALE, Profile, Development, offset_truth, working_arrays, SCENARIOS
from profile_inverse import MAX_BETA

PROTOCOL_HASH = '02b2b566da48896868b2d6ffed9ecd43d93c3bc0905bdd25a393dc61e8e81534'
REFERENCE = WORK / 'b2_calibration_aware_diagnosis' / 'results'
GZIP = {'method': 'gzip', 'mtime': 0}
CASES = ['gain_sd_pct','cal_bias_pct','gain_seed']


def read_comparators(reference):
    data = pd.read_csv(reference / 'predictions.csv.gz', float_precision='round_trip')
    data = data.loc[data.method.isin(['J2_cal','R_cal']) & data.covariance.isin(['A','none']) &
                    data.cal_sd_pct.eq(CAL['cal_sd_pct']) & data.gain_sd_pct.isin(CAL['gain_sd_pct']) &
                    data.cal_bias_pct.isin(CAL['cal_bias_pct'])]
    assert len(data) == 390*2*21*2
    assert not data.duplicated(['engine','cycle','budget','method',*CASES]).any()
    return data.set_index(['engine','cycle','budget','method']).sort_index()


def independent_instruments(data, fit, gains, engine, cycle, rows, cases):
    i = np.array([SCENARIOS.index((level, seed)) for level, _, seed in cases])
    b = gains[i, rows[0]]
    assert np.all(gains[i][:,rows] == b[:,None])
    draw = np.array([np.random.default_rng(np.random.SeedSequence(
        [CAL['calibration_seed_namespace'],int(engine),int(cycle),int(seed)])).standard_normal()
        for _, _, seed in cases])
    observed = b + (CAL['cal_sd_pct']*draw + cases[:,1])/100
    raw = data.raw[fit.held[rows]]
    sensors = np.broadcast_to(raw, (len(b), *raw.shape)).copy()
    sensors[:,:,NC] *= (1+b)[:,None]
    return b, observed, sensors


def assemble(model, fit, w, white):
    scale, centre = fit.model.y_scale.scale_, fit.model.y_scale.mean_
    base = model.predict(w, np.broadcast_to(centre, (len(w), 2)))
    slopes = model.native_sensitivity(w) * scale
    a, g, d = working_arrays(slopes, fit.reference[:,NC]+base[:,NC],
                             np.broadcast_to(white,(len(w),14,14)), FULL)
    return base, a, g, d


def geometry(a,v,actual,ref_design):
    p = TAU**-2
    h = a.T @ a
    c = a.T @ v
    f = h - np.outer(c,c)/(v @ v+p)
    eigen = np.linalg.eigvalsh(f)
    dnorm = np.linalg.norm(a,axis=0)
    rnorm = np.linalg.norm(ref_design,axis=0)
    cosine = (a*ref_design).sum(axis=0)/np.maximum(dnorm*rnorm,1e-14)
    return dict(rank_ok=bool(eigen[0] > PROTOCOL['numerical']['full_rank_rtol']**2*eigen[1]),
        min_singular=float(np.sqrt(max(0,eigen[0]))), condition=float(np.sqrt(eigen[1]/max(eigen[0],1e-30))),
        eff_column_cosine_to_ridge=float(cosine[0]), flow_column_cosine_to_ridge=float(cosine[1]),
        forward_sensor_rmse=float(np.sqrt(np.mean(actual**2))))


def fold(data, e, comparators, out):
    t = perf_counter()
    tables = defaultdict(list)
    fit = data.fit((e,))
    assert np.all(data.units[fit.held] == e)
    design, ops = training_design(data,e,fit)
    tables['operator_audit'].extend(ops)
    tables['preflight'].extend(preflight(design,e))
    print(f'Engine {e} · Operatoren und Gradienten geprüft', flush=True)
    models = {'J2_cal':fit.model}
    saved = {}
    for lam, name in zip(PROTOCOL['lambda'], ('NN_sensor','NN_diagnostic')):
        models[name], trace = train(design,lam)
        tables['training_trace'].extend(dict(outer_engine=int(e),method=name,lambda_weight=lam,**x) for x in trace)
        model = models[name]
        saved[name] = dict(weights=[w.tolist() for w in model.weights],
                           scalers=[{'mean':s.mean_.tolist(),'scale':s.scale_.tolist()}
                                    for s in (model.w_scale,model.y_scale,model.r_scale)])
    (out / f'checkpoint_engine_{e}.json').write_text(json.dumps(saved,separators=(',',':'))+'\n')
    rows, errors = data.oof((e,))
    assert np.array_equal(rows,fit.train) and e not in data.units[rows]
    white = a_whitener(errors,fit.model)
    bound = fit.model.y_scale.transform(data.y[fit.train])
    lower, upper = bound.min(axis=0), bound.max(axis=0)
    scale, centre = fit.model.y_scale.scale_, fit.model.y_scale.mean_
    w = data.w[fit.held]
    historical_gains = offset_truth(data.ids.iloc[fit.held])
    matrices = {name:assemble(model,fit,w,white) for name,model in models.items()}
    for n, (key, whole) in enumerate((pair for pair in data.all64.items() if pair[0][0] == e)):
        target = data.y[whole[0]]
        assert np.all(data.y[whole] == target)
        for budget in BUDGETS:
            indices = data.s4[key] if budget == 8 else whole
            ix = np.searchsorted(fit.held,indices)
            np.testing.assert_array_equal(fit.held[ix],indices)
            tags = dict(engine=int(e),cycle=int(key[1]),budget=budget)
            archived = comparators.loc[(e,key[1],budget,'J2_cal')].sort_values(CASES)
            rf = comparators.loc[(e,key[1],budget,'R_cal')].sort_values(CASES)
            cases = archived[CASES].to_numpy()
            np.testing.assert_array_equal(cases,rf[CASES].to_numpy())
            assert set(map(tuple,cases)) == {(level,bias,seed) for level in CAL['gain_sd_pct']
                for bias in CAL['cal_bias_pct'] for seed in ([0] if level==0 else CAL['gain_seeds_for_nonzero'])}
            true_gain, b_cal, sensors = independent_instruments(data,fit,historical_gains,e,key[1],ix,cases)
            for baseline in (archived,rf):
                np.testing.assert_allclose(b_cal,baseline.cal_observation,atol=2e-15,rtol=0.)
            observations = sensors - fit.reference[ix]
            truth_z = (target-centre)/scale
            ridge_geometry = matrices['J2_cal'][1][ix].reshape(-1,2)
            ridge_gain = matrices['J2_cal'][2][ix].ravel()
            ridge_operator = fitted_operator(ridge_geometry[None],ridge_gain[None])[0][0]
            max_gap = 0.
            for name,(base,a0,g0,d0) in matrices.items():
                a, g, d = a0[ix].reshape(-1,2), g0[ix].ravel(), d0[ix].reshape(-1,2)
                x = ((observations - base[ix]) @ white.T).reshape(len(cases),-1)
                profile = Profile(a,g,d,x,lower,upper)
                z,beta = calibrated(profile,b_cal,CAL['cal_sd_pct']/100)
                native = centre+z*scale
                assert np.isfinite(native).all() and np.isfinite(beta).all()
                if name == 'J2_cal':
                    np.testing.assert_allclose(native,archived[['pred_eff','pred_flow']],atol=3e-7,rtol=0.)
                    max_gap = float(np.max(np.abs(native-archived[['pred_eff','pred_flow']].to_numpy())))
                if n in (8,56):
                    k = np.flatnonzero((cases[:,0]==.5)&(cases[:,1]==0))[0]
                    gap = check_profile(profile,z[k],beta[k],b_cal[k],CAL['cal_sd_pct']/100,k)
                    tables['solver_audit'].append(dict(**tags,method=name,objective_gap=gap))
                err = (data.raw[indices]-fit.reference[ix]-base[ix]) @ white.T
                err = err.ravel() - a @ truth_z
                tables['forward_by_flight'].append(dict(**tags,method=name,
                    projected_error_eff=float((ridge_operator @ err)[0]),
                    projected_error_flow=float((ridge_operator @ err)[1]),
                    **geometry(a,g,err,ridge_geometry)))
                active = (np.abs(z-lower)<1e-7) | (np.abs(z-upper)<1e-7)
                for k, (sd,bias,seed) in enumerate(cases):
                    tables['predictions'].append(dict(**tags,method=name,gain_sd_pct=sd,cal_bias_pct=bias,
                        gain_seed=int(seed),cal_observation=b_cal[k],true_gain=true_gain[k],true_eff=target[0],
                        true_flow=target[1],pred_eff=native[k,0],pred_flow=native[k,1],gain_hat=beta[k]*OFFSET_SCALE,
                        bound_eff=active[k,0],bound_flow=active[k,1],bound_any=active[k].any(),
                        gain_bound=abs(beta[k])>=MAX_BETA-1e-7))
            for k, (sd,bias,seed) in enumerate(cases):
                row = rf.iloc[k]
                tables['predictions'].append(dict(**tags,method='R_cal',gain_sd_pct=sd,cal_bias_pct=bias,
                    gain_seed=int(seed),cal_observation=b_cal[k],true_gain=true_gain[k],true_eff=target[0],
                    true_flow=target[1],pred_eff=row.pred_eff,pred_flow=row.pred_flow,gain_hat=b_cal[k],
                    bound_eff=np.nan,bound_flow=np.nan,bound_any=np.nan,gain_bound=np.nan))
            tables['archive_replay'].append(dict(**tags,largest_J2_native_gap=max_gap,
                                                 n_comparisons=len(cases),calibration_matches=True))
    for k,v in tables.items():
        dest = out / f'engine_{e}'
        dest.mkdir(exist_ok=True)
        suffix = 'csv.gz' if k=='predictions' else 'csv'
        pd.DataFrame(v).to_csv(dest / f'{k}.{suffix}',index=False,
                               compression=GZIP if suffix.endswith('.gz') else None)
    print(f'Engine {e} · beide Netze und Diagnosen gespeichert · {perf_counter()-t:.1f} s',flush=True)


def main(args):
    assert sha256((HERE/'protocol.json').read_bytes()).hexdigest() == PROTOCOL_HASH
    historical = json.loads((WORK/'b2_structured_forward_pilot'/'protocol.json').read_text())['network']
    for name,value in NETWORK.items():
        source_name = {'seed':'initialization_seed','batch_flights':'flights_per_batch'}.get(name,name)
        assert historical[source_name] == value, (name,historical[source_name],value)
    args.out.mkdir(exist_ok=True,parents=True)
    data = Development(args.h5,args.inner_archive)
    comparators = read_comparators(args.reference)
    for e in args.engines:
        fold(data,int(e),comparators,args.out)
    pd.DataFrame(data.audit).to_csv(args.out/'nested_fit_audit.csv',index=False)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--h5',type=Path,required=True)
    cli.add_argument('--reference',type=Path,default=REFERENCE)
    cli.add_argument('--inner-archive',type=Path,default=ARCHIVE)
    cli.add_argument('--out',type=Path,default=HERE/'run_data')
    cli.add_argument('--engines',type=int,nargs='+',default=ENGINES)
    main(cli.parse_args())
