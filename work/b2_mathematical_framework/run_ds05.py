"""Estimate DS05 flight health using fold-local indicators and offset-aware inversion."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from phase51_inputs import HERE, PHASE42, SCENARIOS, WORK
from common import ENGINES, NC, SENSORS, cache, difficult, crossfit_reference, healthy, load_pool
from forward_feasibility import train_models
from inverse import Support, covariance
from run_pilot import archived_choices, pair_cache, partitions, split
from linear_information import OFFSET_SCALE, MODES, Records, geometry, response_fields
from profile_inverse import MAX_BETA, Profile, active_box

FULL = np.arange(len(SENSORS))
NO_NC = FULL[FULL != NC]
BASE_MASKS = {"full14": FULL, "full_noNc": NO_NC, "Nc_only": np.array([NC]),
              "analog7": np.array([SENSORS.index(n) for n in ("T24","T30","T48","P24","Ps30","Nc","Wf")])}
BUDGETS = (8, 64)
WEIGHTS = ("diag", "shrink")


def outer_models(ids, w, raw, target, train, held, engine, train_r, folder):
    groups, cycles = ids.engine.to_numpy(), ids.cycle.to_numpy()
    model = train_models(w[train], target[train], train_r)["joint"]
    center = model.y_scale.mean_
    child_design, inner_errors, audit = [], [], []
    for inner in ENGINES[ENGINES != engine]:
        child_tr, child_all = split(groups, (engine, inner))
        child_he = child_all[groups[child_all] == inner]
        assert np.isin(child_tr, train).all() and np.isin(child_he, train).all()
        assert not np.isin(held, np.r_[child_tr, child_he]).any()
        cr, hr = crossfit_reference(w, raw, groups, cycles, child_tr, child_he)
        child = train_models(w[child_tr], target[child_tr], cr)["joint"]
        errors = child.predict(w[child_he], target[child_he])-hr
        saved = pair_cache(folder, (engine, inner), groups)
        pos = np.searchsorted(saved["held"], child_he)
        np.testing.assert_array_equal(saved["held"][pos], child_he)
        np.testing.assert_allclose(errors, saved["forward_error"][pos], atol=1e-8, rtol=1e-9)
        early = child_tr[cycles[child_tr] <= healthy.EARLY_MAX_CYCLE]
        sc, knn = healthy.fit_reference(w, raw, early)
        child_ref_nc = knn.predict(sc.transform(w[held]))[:, NC]
        child_center_nc = child.predict(w[held], np.broadcast_to(center, (len(held), 2)))[:, NC]
        child_design.append((child.native_sensitivity(w[held]), child_ref_nc + child_center_nc))
        inner_errors.append(errors)
        audit.append(dict(engine=int(engine), inner=int(inner), n_fit=len(child_tr),
                          n_covariance=len(child_he), trained="|".join(map(str, np.unique(groups[child_tr])))))
    return model, child_design, covariance(np.concatenate(inner_errors), model.r_scale.scale_), audit


class FoldObservations:
    def __init__(self, model, obs, w, reference, cov, kids):
        self.mean = model.y_scale.mean_
        self.scale = model.y_scale.scale_
        self.base = model.predict(w, np.broadcast_to(self.mean, (len(w), 2)))
        self.h = model.native_sensitivity(w)*self.scale[None, None, :]
        self.nc = reference[:, NC] + self.base[:, NC]
        self.centered = obs - self.base[None, :, :]
        self.sd = model.r_scale.scale_
        self.cov = cov
        self.kids = kids

    def matrices(self, rows, channels, weight):
        """Only observed, already disturbed residuals are passed into the estimator."""
        c = self.cov[weight][np.ix_(channels, channels)]
        w = np.linalg.solve(np.linalg.cholesky(c), np.diag(1/self.sd[channels]))
        h = self.h[rows][:, channels, :]
        a = (w @ h).reshape(-1, 2)
        x = (self.centered[:, rows][:, :, channels] @ w.T).reshape(len(self.centered), -1)
        ncv = np.flatnonzero(channels == NC)
        unit = w[:, ncv[0]] if len(ncv) else np.zeros(len(channels))
        g = np.outer(self.nc[rows], unit * OFFSET_SCALE).ravel()
        d = (unit[None, :, None] * self.h[rows, NC, None, :]*OFFSET_SCALE).reshape(-1, 2)
        return a, g, d, x, w, unit

    def child_record(self, rows, channels, whitener, unit, weights):
        for derivative, nc in self.kids:
            a = (whitener @ (derivative[rows][:, channels, :]*self.scale[None, None, :])).reshape(-1, 2)
            g = np.outer(nc[rows], unit*OFFSET_SCALE).ravel()
            yield response_fields(weights @ np.column_stack((a, g)))


def supports(support, rows, good, clouds, z):
    selected = np.unique(rows)
    eligible = selected[good[selected]]
    local_hits = np.zeros(len(z))
    dense_hits = np.zeros(len(z))
    global_eq = support.global_hull[1]
    in_global = (z @ global_eq[:, :2].T + global_eq[:, 2] <= 1e-10).all(axis=1)
    for i in eligible:
        pairs, eq = clouds[i]
        if eq is not None:
            inside = (z @ eq[:, :2].T + eq[:, 2] <= 1e-10).all(axis=1)
            local_hits += inside
            start = np.flatnonzero(inside)
            if len(start):
                dist = ((z[start, None, :] - pairs[None, :, :])**2).sum(axis=2).min(axis=1)
                dense_hits[start] += dist <= .5**2
    return in_global, local_hits/len(selected), dense_hits/len(selected)


def scenario_records(tags, method, z, beta, profile, exact, target_scaler, trace, geometry_ok=True):
    native = z*target_scaler[1] + target_scaler[0]
    scores = profile.reconstructed_rms(z, beta, exact)
    true_model_scores = scores if exact else profile.reconstructed_rms(z, beta, True)
    active = active_box(z, profile.lo, profile.hi) if "indicator" not in method else np.zeros(len(z), bool)
    for j in range(len(native)):
        yield dict(**tags, scenario=j, method=method, pred_eff=native[j, 0], pred_flow=native[j, 1],
                   estimated_offset=beta[j]*OFFSET_SCALE, reconstructed_rms=scores[j],
                   rms_in_exact_mean=true_model_scores[j],
                   health_bound=active[j], offset_bound=bool(np.isfinite(beta[j]) and abs(beta[j])>=MAX_BETA-1e-4
                                                           and exact),
                   finite=bool(np.isfinite(z[j]).all() and geometry_ok), global_support=trace[0][j],
                   local_support_fraction=trace[1][j], local_dense_fraction=trace[2][j])


def fits_for(profile, name, fit, penalty):
    n = len(profile.x)
    missing = np.full(n, np.nan)
    variants = [("J2" if name == "full14" else "J2_noNc", profile.known(), np.zeros(n)
                 if name == "full14" else missing, False, True)]
    for mode, indicator in fit.items():
        if mode == "known" and name == "full_noNc":
            label = "indicator_noNc"
        elif name == "full14":
            label = "indicator_" + mode
        else:
            continue
        if indicator.weights is None:
            z = np.full((n, 2), np.nan)
        else:
            z = profile.x @ indicator.weights.T
        beta = (profile.xg - z @ profile.ag) / (profile.gg + (penalty if mode == "shrink_offset" else 0.)) if (
            mode != "known" and profile.gg > 0) else np.zeros(n) if name == "full14" else missing
        variants.append((label, z, beta, False, indicator.weights is not None))
    if name == "full14":
        for style, func in (("linear", profile.linear_free), ("exact", profile.exact)):
            for mode, lam in (("free", 0.), ("regularized", penalty)):
                z, beta = func(lam)
                variants.append((style + "_" + mode, z, beta, style == "exact", True))
    return variants


def verify_exact(profile, variant, penalty, e, cycle, size):
    out = []
    z, beta = variant[1:3]
    for j in (0, 30):
        x = profile.x[j]
        def residual(q):
            a = profile.a + q[2]*profile.d
            v = x - q[2]*profile.g - a @ q[:2]
            return np.r_[v, np.sqrt(penalty)*q[2]]

        loss = np.sum(residual(np.r_[z[j], beta[j]])**2)
        fits = [least_squares(residual, np.r_[np.clip(start, profile.lo, profile.hi), b],
                              bounds=(np.r_[profile.lo, -MAX_BETA], np.r_[profile.hi, MAX_BETA]),
                              ftol=1e-12, xtol=1e-12, gtol=1e-12)
                for start, b in ((np.zeros(2), -15), (np.zeros(2), 0), (np.zeros(2), 15))]
        assert all(f.success for f in fits)
        best = min(2*f.cost for f in fits)
        np.testing.assert_allclose(loss, best, rtol=1e-9, atol=1e-8)
        out.append(dict(engine=int(e), cycle=int(cycle), budget=size, scenario=j, method=variant[0],
                        objective=loss, multistart_objective=best, absolute_difference=abs(loss-best)))
    return out


def matching_calculation(ids, held, difficult_pairs, pairs, masks, design, lo, hi, penalties, baseline, e):
    """Keep archived repeated links and both original W-matching directions."""
    output = []
    for rec in difficult_pairs.itertuples():
        for side in ("a", "b"):
            if getattr(rec, f"engine_{side}") != e:
                continue
            for match_direction, part in pairs[rec.contrast_id].groupby("held_fold_side"):
                indices = part[f"idx_{side}"].to_numpy()
                rows = np.searchsorted(held, indices)
                np.testing.assert_array_equal(held[rows], indices)
                meta = dict(contrast_id=int(rec.contrast_id), endpoint=side, matching_direction=match_direction,
                            budget=-1, n_links=len(rows))
                for label, rp in (("R", baseline["baseline"][0, rows]), ("R_noNc", baseline["baseline_without_nc"][rows])):
                    p = rp.mean(axis=0)
                    output.append(dict(**meta, method=label, weight="none", pred_eff=p[0], pred_flow=p[1]))
                for weight in WEIGHTS:
                    for mask in ("full14", "full_noNc"):
                        a, g, d, x, _, _ = design.matrices(rows, masks[mask], weight)
                        profile = Profile(a,g,d,x[:1],lo,hi)
                        penalty = penalties[weight, 8]
                        geoms = {m: geometry(a,g,m,penalty) for m in MODES}
                        for name, z, _, _, _ in fits_for(profile,mask,geoms,penalty):
                            native = (z*design.scale+design.mean)[0]
                            output.append(dict(**meta, method=name, weight=weight,
                                               pred_eff=native[0], pred_flow=native[1]))
    return output


def run(out, prepared, inner):
    ids, w, raw, truth = load_pool()
    groups, cycles = ids.engine.to_numpy(), ids.cycle.to_numpy()
    domains = archived_choices(ids)
    previous = json.loads((PHASE42/"pilot_config.json").read_text())
    variance = pd.read_csv(PHASE42/"within_flight_variance.csv")
    difficult_pairs, matched = difficult(ids)
    pairs = {k: x for k,x in matched.groupby("contrast_id")}
    archived = pd.read_csv(PHASE42/"predictions_by_flight.csv", usecols=[
        "engine","cycle","budget","sensor_set","disturbance","seed","method","weight","pred_eff","pred_flow"])
    archived = archived.query("method=='J2' and sensor_set=='full14'").set_index(
        ["engine","cycle","budget","disturbance","seed","weight"]).sort_index()
    pred, raw_signals, audit, timings, verifications, matches = [], [], [], [], [], []
    covariances, offsets = [], []
    diagnostic = Records()
    for e in ENGINES:
        begin = perf_counter()
        ref = cache(e,"reference")
        train, held = ref["train"], ref["held"]
        with np.load(prepared/f"fold_{e}.npz", allow_pickle=False) as save:
            loaded = {k: save[k] for k in save.files}
        np.testing.assert_array_equal(loaded["held"],held)
        model, kids, cov, logs = outer_models(ids,w,raw,truth,train,held,e,ref["train_r"],inner)
        audit.extend(logs)
        for k, C in cov.items():
            np.testing.assert_allclose(C, previous["weight_cfg"][e-1]["covariances"][k], atol=1e-11, rtol=1e-10)
        penalty = {(k,n):float(variance.query("fold==@e and weight==@k and budget==@n").variance_ratio.median())
                   for k in WEIGHTS for n in BUDGETS}
        assert all(np.isfinite(p) and p>0. for p in penalty.values())
        covariances.append(dict(engine=int(e), covariance={k: v.tolist() for k,v in cov.items()},
                                health_center=model.y_scale.mean_.tolist(), health_scale=model.y_scale.scale_.tolist(),
                                sensor_scale=model.r_scale.scale_.tolist(),
                                offset_penalty={f"{k}_{n}":v for (k,n),v in penalty.items()}))
        setup = FoldObservations(model,loaded["observed_residual"],w[held],loaded["healthy"],cov,kids)
        support = Support(model,w[train],truth[train],groups[train],cycles[train])
        good, clouds = support.neighborhoods(model,w[held])
        lo, hi = support.z.min(axis=0), support.z.max(axis=0)
        wm = np.median(w[train].reshape(-1,64,4),axis=1)
        thresholds = np.median(wm,axis=0)
        largest = 0.
        for rank, (flight, all_rows) in enumerate(partitions(ids.iloc[held]).items()):
            for n in BUDGETS:
                rows = all_rows if n==64 else np.searchsorted(held,domains[flight])
                assert len(rows)==n and np.isin(rows,all_rows).all()
                flight_w = np.median(w[held[rows]],axis=0)
                region = "|".join(f"{key}_{'high' if flight_w[j]>=thresholds[j] else 'low'}"
                                  for j,key in ((0,"alt"),(2,"TRA")))
                meta = dict(engine=int(e),cycle=int(flight[1]),budget=n,regime=region, W_alt=flight_w[0],
                            W_Mach=flight_w[1],W_TRA=flight_w[2],W_T2=flight_w[3])
                for name, value in zip(SENSORS, setup.centered[0,rows].mean(axis=0)):
                    raw_signals.append(dict(**meta,sensor=name,mean_centered_residual=value))
                for method, val in (("R",loaded["baseline"][:,rows].mean(axis=1)),
                                    ("R_noNc",np.broadcast_to(loaded["baseline_without_nc"][rows].mean(axis=0),(len(SCENARIOS),2)))):
                    zs = (val-setup.mean)/setup.scale
                    glob, loc, den = supports(support,rows,good,clouds,zs)
                    for j,p in enumerate(val):
                        pred.append(dict(**meta,weight="none",scenario=j,method=method,pred_eff=p[0],pred_flow=p[1],
                                         estimated_offset=0. if method=="R" else np.nan,finite=True,
                                         global_support=glob[j],local_support_fraction=loc[j],
                                         local_dense_fraction=den[j],health_bound=False,offset_bound=False))
                masks = BASE_MASKS.copy()
                if rank in (0,32,64):
                    masks.update({f"only_{s}":np.array([j]) for j,s in enumerate(SENSORS) if j!=NC})
                    masks.update({f"drop_{s}":FULL[FULL!=j] for j,s in enumerate(SENSORS) if j!=NC})
                for group, channels in masks.items():
                    for weight in WEIGHTS:
                        a,g,d,x,whitener,unit = setup.matrices(rows,channels,weight)
                        key = dict(source="DS05",point=f"{e}/{flight[1]}",engine=int(e),cycle=int(flight[1]),
                                   budget=n,sensor_set=group,covariance=weight,regime=region,design="observed_points")
                        lam = penalty[weight,n]
                        geoms = diagnostic.designs(key,a,g,setup.scale,lam)
                        if group in ("full14","full_noNc","analog7"):
                            for mode, fit in geoms.items():
                                if fit.weights is None:
                                    continue
                                tags = dict(**key,mode=mode)
                                size = len(channels)
                                coeff = fit.weights.reshape(2,n,size) @ whitener
                                diagnostic.channel_weights(tags, coeff, [SENSORS[j] for j in channels])
                                for k,row in enumerate(setup.child_record(rows,channels,whitener,unit,fit.weights)):
                                    diagnostic.responses.append(dict(**tags,design_variant=f"inner_omit_{[q for q in ENGINES if q!=e][k]}",**row))
                        if group not in ("full14","full_noNc"):
                            continue
                        profile = Profile(a,g,d,x,lo,hi)
                        for variant in fits_for(profile,group,geoms,lam):
                            name,z,beta,exact,okay = variant
                            scalar = (setup.mean,setup.scale)
                            pred.extend(scenario_records(dict(**meta,weight=weight),name,z,beta,profile,exact,
                                                         scalar,supports(support,rows,good,clouds,z),okay))
                            if group=="full14" and name=="J2":
                                keys = [(e,flight[1],n,"clean" if s==0 else f"Nc_offset_{l:g}",s,weight)
                                        for l,s in SCENARIOS if l in (0.,.1,.5)]
                                actual = (z*setup.scale+setup.mean)[[l in (0.,.1,.5) for l,_ in SCENARIOS]]
                                expected = archived.loc[keys,["pred_eff","pred_flow"]].to_numpy()
                                largest = max(largest,float(np.max(np.abs(actual-expected))))
                                np.testing.assert_allclose(actual,expected,atol=1e-10,rtol=0.)
                            if name.startswith("exact_") and weight=="shrink" and rank==32:
                                verifications.extend(verify_exact(profile,variant,lam if name.endswith("regularized") else 0.,
                                                                  e,flight[1],n))
                offsets.extend(dict(engine=int(e),cycle=int(flight[1]),budget=n,scenario=j,true_offset=b)
                               for j,b in enumerate(loaded["true_offset"][:,rows[0]]))
        matches.extend(matching_calculation(ids,held,difficult_pairs,pairs,BASE_MASKS,setup,lo,hi,penalty,loaded,e))
        timings.append(dict(engine=int(e),elapsed=perf_counter()-begin,max_archived_J2_difference=largest,
                            max_archived_R_difference=float(loaded["max_archived_R_difference"])))
        print(f"Engine {e} · {perf_counter()-begin:.1f} s · J2 archive difference {largest:.3g}",flush=True)
    tables = {"prediction_stage":pred,"offset_truth":offsets,"raw_sensor_signals":raw_signals,
              "fold_audit":audit,"run_times":timings,"exact_solver_verification":verifications,"matched_predictions":matches}
    tables.update({name:getattr(diagnostic,name) for name in ("sensitivity","information","noise","responses","weights")})
    for name, data in tables.items():
        pd.DataFrame(data).to_csv(out/f"ds05_{name}.csv",index=False)
    (out/"ds05_model_setup.json").write_text(json.dumps(covariances,indent=2),encoding="utf-8")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    cli.add_argument("--prepared",type=Path,default=HERE/"run_data")
    cli.add_argument("--inner",type=Path,default=PHASE42/"inner")
    args = cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    run(args.out,args.prepared,args.inner)
