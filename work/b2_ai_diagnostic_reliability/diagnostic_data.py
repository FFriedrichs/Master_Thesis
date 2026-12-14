"""Reproduce the existing inversion and extract only inference-time diagnostics."""
from dataclasses import dataclass
from functools import lru_cache
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import norm
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
for dirname in ('b2_structured_forward_pilot', 'b2_calibration_aware_diagnosis'):
    sys.path.insert(0, str(WORK / dirname))
from calibration import calibrated, effective
from models import (ARCHIVE, ENGINES, FULL, NC, WITHOUT, Development, OFFSET_SCALE, Profile,
                    SCENARIOS, covariance, healthy, offset_truth, train_models, working_arrays)
from inverse import Support
from profile_inverse import MAX_BETA
from structured_model import Structured

P55A = WORK / 'b2_calibration_aware_diagnosis' / 'results'
P55B = WORK / 'b2_diagnostic_weighted_learning' / 'results'
P54A = WORK / 'b2_model_discrepancy' / 'results'
PROTOCOL = json.loads((HERE / 'protocol.json').read_text())
TARGETS = ('eff','flow')
BUDGETS = tuple(PROTOCOL['budgets'])
SEVERE = PROTOCOL['strong_flow_limit']
POLICY = PROTOCOL['primary']
Z90 = float(norm.ppf(.95))
FEATURES = tuple(PROTOCOL['feature_contract'])
GZIP = {'method': 'gzip', 'mtime': 0}


@dataclass(frozen=True)
class Scenario:
    name: str
    gain_sd: float = .5
    cal_sd: float = .01
    cal_bias: float = 0.
    mode: str = 'calibrated'


SCENARIO_SET = (Scenario('primary'),Scenario('sd_0025',cal_sd=.025),Scenario('sd_005',cal_sd=.05),
                Scenario('bias_minus',cal_bias=-.05),Scenario('bias_plus',cal_bias=.05),
                Scenario('clean',gain_sd=0),Scenario('free_gain',mode='free'),
                Scenario('missing_nc',mode='missing'))


def scenarios(s):
    return [seed for gain,seed in SCENARIOS if gain==s.gain_sd]


def science_split(outer):
    cal = (outer-2) % 6 + 1
    risk = tuple(int(e) for e in ENGINES if e not in (outer,cal))
    assert len(set((outer,cal,*risk))) == 6
    return risk,cal


class Data(Development):
    @lru_cache(maxsize=None)
    def two_engine_errors(self, excluded):
        """Deepest A-covariance fit, with the historical leave-engine Healthy Reference."""
        train = np.flatnonzero(~np.isin(self.units,excluded))
        held = np.flatnonzero(np.isin(self.units,excluded))
        groups = np.unique(self.units[train])
        assert len(groups)==2 and len(train)==8320
        early = train[self.cycles[train]<=healthy.EARLY_MAX_CYCLE]
        tr = np.empty((len(train),14))
        for engine in groups:
            own = self.units[train]==engine
            reference = early[self.units[early]!=engine]
            scaler, knn = healthy.fit_reference(self.w,self.raw,reference)
            tr[own] = self.raw[train[own]]-knn.predict(scaler.transform(self.w[train[own]]))
        scaler, knn = healthy.fit_reference(self.w,self.raw,early)
        measured = self.raw[held]-knn.predict(scaler.transform(self.w[held]))
        response = train_models(self.w[train],self.y[train],tr)['joint']
        self.audit.append(dict(excluded='|'.join(map(str,excluded)),n_train=len(train),
                               n_held=len(held),max_archive_error_gap=None))
        return held, measured-response.predict(self.w[held],self.y[held])

    @lru_cache(maxsize=None)
    def a_covariance(self,excluded):
        """Only OOF scoring errors from engines in the current point-training set."""
        fit = self.fit(excluded)
        blocks = []
        inner_splits = []
        for engine in np.unique(self.units[fit.train]):
            omit = tuple(sorted((*excluded,int(engine))))
            if len(omit)==4:
                held, error = self.two_engine_errors(omit)
            else:
                child = self.fit(omit)
                held, error = child.held,child.error
            part = self.units[held]==engine
            blocks.append(error[part])
            inner_fit = tuple(int(e) for e in ENGINES if e not in omit)
            assert not set(inner_fit).intersection(omit) and part.sum()==4160
            inner_splits.append(dict(covariance_scored_engine=int(engine),
                                     covariance_fit_engines='|'.join(map(str,inner_fit)),
                                     covariance_n_fit_engines=len(inner_fit),covariance_scored_rows=int(part.sum())))
        scale = fit.model.r_scale.scale_
        cov = covariance(np.concatenate(blocks),scale)['shrink']*np.outer(scale,scale)
        return cov,inner_splits


def white_matrix(cov,channels):
    chosen = cov[np.ix_(channels,channels)]
    return np.linalg.solve(np.linalg.cholesky(chosen),np.eye(len(channels)))


def nn_from_archive(engine):
    checkpoint = json.loads((P55B/f'checkpoint_engine_{engine}.json').read_text())['NN_sensor']
    scalers = []
    for record in checkpoint['scalers']:
        scale = StandardScaler()
        scale.mean_ = np.array(record['mean'])
        scale.scale_ = np.array(record['scale'])
        scale.n_features_in_ = len(scale.mean_)
        scalers.append(scale)
    return Structured([np.array(x) for x in checkpoint['weights']],*scalers)


def flight_measurements(raw,reference,cycle,engine,seeds,b,s):
    """Injected gain is used here to synthesize observations only."""
    x = np.broadcast_to(raw,(len(seeds),*raw.shape)).copy()
    if s.mode != 'missing':
        x[:,:,NC] *= (1+b)[:,None]
    cal = np.full(len(seeds),np.nan)
    if s.mode=='calibrated':
        trials = [np.random.default_rng(np.random.SeedSequence(
            [PROTOCOL['seed_namespace'],int(engine),int(cycle),int(seed)])).standard_normal() for seed in seeds]
        cal = b + (s.cal_sd*np.array(trials)+s.cal_bias)/100
    return x-reference,cal


def geometry(model,w,reference,white,channels,centre,scale):
    base = model.predict(w,np.broadcast_to(centre,(len(w),2)))
    slopes = model.native_sensitivity(w)*scale
    a,g,d = working_arrays(slopes,reference[:,NC]+base[:,NC],
        np.broadcast_to(white,(len(w),len(channels),len(channels))),channels)
    return base, a.reshape(-1,2),g.ravel(),d.reshape(-1,2)


def build_profile(model,w,reference,white,channels,centre,scale,lo,hi,x):
    base,a,g,d = geometry(model,w,reference,white,channels,centre,scale)
    observed = ((x-base)[:,:,channels] @ white.T).reshape(len(x),-1)
    return Profile(a,g,d,observed,lo,hi)


def solve(problem,cal,s):
    if s.mode=='calibrated':
        q,beta = calibrated(problem,cal,s.cal_sd/100)
    elif s.mode=='free':
        q,beta = problem.exact(0.)
    else:
        q,beta = problem.known(),np.zeros(len(problem.x))
    return q,beta


def inference_features(profile,z,beta,cal,s,scale,lo,hi,support,healthy_ratio,w_standard):
    """This interface has measurements and fitted quantities only, with no simulator truth."""
    records = []
    width = hi-lo
    for j,(q,b) in enumerate(zip(z,beta)):
        a = profile.a+b*profile.d
        v = profile.g+profile.d@q
        r = profile.x[j]-a@q-b*profile.g
        tau = s.cal_sd/100/OFFSET_SCALE if s.mode=='calibrated' else np.inf
        if s.mode=='missing':
            info = a.T@a
            k = np.linalg.solve(info,a.T)
            cov = k@k.T
        else:
            info,k,k_cal,_ = effective(a,v,tau)
            cov = k@k.T
            if np.isfinite(tau):
                cov += tau**2*np.outer(k_cal,k_cal)
        np.testing.assert_allclose(cov,np.linalg.inv(info),rtol=1e-8,atol=1e-10)
        values = np.linalg.eigvalsh(info)
        assert np.all(values>0)
        sigma = 100*scale*np.sqrt(np.diag(cov))
        distance = np.maximum(0,np.minimum(q-lo,hi-q))/width
        at_bound = (np.abs(q-lo)<1e-7)|(np.abs(q-hi)<1e-7)
        common = dict(
            weak_singular_per_sqrt_m=np.sqrt(values[0]/len(r)),condition=np.sqrt(values[1]/values[0]),
            residual_rms=np.sqrt(np.mean(r**2)),fraction_W_unsupported=1-support.mean(),
            healthy_distance_ratio=float(np.median(healthy_ratio)),
            W_spread=float(np.sqrt(np.mean(np.var(w_standard,axis=0)))),
            abs_cal_observation_pct=abs(cal[j])*100 if s.mode=='calibrated' else 0.,
            abs_cal_fit_gap_pct=abs(b*OFFSET_SCALE-cal[j])*100 if s.mode=='calibrated' else 0.)
        records.append([dict(**common,formal_sd_pp=sigma[i],target_box_distance=distance[i],
                             target_at_bound=int(at_bound[i])) for i in range(2)])
    return records


def scope_predictions(data,outer,target,excluded,role,scenario_set,audit,nn=None,archive=None,replay=None):
    excluded = tuple(sorted(excluded))
    fit = data.fit(excluded)
    cov,covariance_design = data.a_covariance(excluded)
    own = np.flatnonzero(data.units==target)
    positions = np.searchsorted(fit.held,own)
    np.testing.assert_array_equal(fit.held[positions],own)
    fit_engines = tuple(map(int,np.unique(data.units[fit.train])))
    assert outer not in fit_engines and target not in fit_engines
    for spec in covariance_design:
        assert int(spec['covariance_scored_engine']) in fit_engines
        assert set(map(int,spec['covariance_fit_engines'].split('|'))).issubset(fit_engines)
        audit.append(dict(outer=outer,role=role,scored_engine=target,
                          point_fit_engines='|'.join(map(str,fit_engines)),**spec))
    scale,centre = fit.model.y_scale.scale_,fit.model.y_scale.mean_
    qtr = fit.model.y_scale.transform(data.y[fit.train])
    lo,hi = qtr.min(axis=0),qtr.max(axis=0)
    w = data.w[own]
    ws = fit.model.w_scale.transform(w)
    ref = fit.reference[positions]
    healthy_ratio = fit.healthy_ratio[positions]
    support = Support(fit.model,data.w[fit.train],data.y[fit.train],
                      data.units[fit.train],data.cycles[fit.train])
    ds = support.neighbor.kneighbors(ws,return_distance=True)[0][:,-1]
    good = (ds<=support.threshold) & np.all((ws>=support.w.min(axis=0))&(ws<=support.w.max(axis=0)),axis=1)
    cached_gains = offset_truth(data.ids.iloc[own])
    rows_out, risk_out, nn_out = [], [], []
    for (engine,cycle), pool in data.all64.items():
        if engine!=target:
            continue
        for budget in BUDGETS:
            ids = data.s4[(engine,cycle)] if budget==8 else pool
            rows = np.searchsorted(own,ids)
            np.testing.assert_array_equal(own[rows],ids)
            raw = data.raw[ids]
            for s in scenario_set:
                seeds = scenarios(s) if s.mode!='missing' else [0]
                b = cached_gains[[SCENARIOS.index((s.gain_sd,seed)) for seed in seeds],rows[0]] if s.mode!='missing' else np.zeros(1)
                observations,cal = flight_measurements(raw,ref[rows],cycle,engine,seeds,b,s)
                channels = WITHOUT if s.mode=='missing' else FULL
                white = white_matrix(cov,channels)
                profile = build_profile(fit.model,w[rows],ref[rows],white,channels,centre,scale,lo,hi,observations)
                if archive is None:
                    z,beta = solve(profile,cal,s)
                    pred = centre+z*scale
                else:
                    original = archive.loc[(target,int(cycle),budget,s.name)].loc[seeds]
                    pred = original[['pred_eff','pred_flow']].to_numpy()
                    z = (pred-centre)/scale
                    beta = original.gain_hat.fillna(0.).to_numpy()/OFFSET_SCALE
                    np.testing.assert_allclose(cal,original.cal_observation,atol=2e-15,rtol=0.)
                    if cycle==int(data.cycles[own[0]]):
                        re_z,re_beta = solve(profile,cal,s)
                        prediction_gap = np.max(np.abs(centre+re_z*scale-pred))
                        gain_gap = np.max(np.abs((re_beta-beta)*OFFSET_SCALE))
                        assert prediction_gap <= 3e-7 and gain_gap <= 3e-7
                        replay.append(dict(engine=int(engine),cycle=int(cycle),budget=budget,
                            scenario=s.name,n=len(seeds),max_replay_health_gap=float(prediction_gap),
                            max_replay_gain_gap=float(gain_gap)))
                feat = inference_features(profile,z,beta,cal,s,scale,lo,hi,good[rows],healthy_ratio[rows],ws[rows])
                if nn is not None and s.name in ('sd_0025','sd_005'):
                    nn_profile = build_profile(nn,w[rows],ref[rows],white,channels,centre,scale,lo,hi,observations)
                    zn,_ = solve(nn_profile,cal,s)
                    nn_forecast = centre+zn*scale
                known = data.y[ids[0]]
                for j,seed in enumerate(seeds):
                    label = dict(outer=outer,engine=int(engine),cycle=int(cycle),budget=budget,scenario=s.name,seed=seed)
                    point = dict(**label,cal_observation=cal[j],pred_eff=pred[j,0],pred_flow=pred[j,1],
                                 true_eff=known[0],true_flow=known[1],method='J2')
                    rows_out.append(point)
                    if nn is not None and s.name in ('sd_0025','sd_005'):
                        nn_out.append({**point,'method':'NN_sensor','pred_eff':nn_forecast[j,0],
                                       'pred_flow':nn_forecast[j,1]})
                    for k,name in enumerate(TARGETS):
                        # Attach truth and realized error only after finishing inference features.
                        risk_out.append(dict(**label,role=role,target=name,**feat[j][k],
                            abs_error_pp=100*abs(pred[j,k]-known[k]),signed_error_pp=100*(pred[j,k]-known[k]),
                            severe_flow=known[1]<=SEVERE,cal_sd_pct=s.cal_sd if s.mode=='calibrated' else np.nan))
    return pd.DataFrame(rows_out),pd.DataFrame(risk_out),pd.DataFrame(nn_out)
