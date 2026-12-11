"""Paired LOEO inverse information experiment with explicit virtual-state oracles."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from development import HERE, WORK, VIRTUAL, read, fixed_choices
from common import ENGINES, NC, SENSORS, crossfit_reference, healthy
from inverse import covariance
from linear_information import design_fields, geometry, information_fields, noise_fields
from phase51_inputs import SCENARIOS, offset_truth
from profile_inverse import MAX_BETA, Profile, active_box
from response import AffineResponse
from run_ds05 import FoldObservations

PROTOCOL = json.loads((HERE / "protocol.json").read_text())
SELECT_SCENARIOS = [i for i, (level, _) in enumerate(SCENARIOS) if level in PROTOCOL["offset_sd_percent"]]
VARIANTS = PROTOCOL["oracle_variants"]
SCENARIO_TAGS = [SCENARIOS[i] for i in SELECT_SCENARIOS]
PREVIOUS_METHODS = {"J2": ("no", "zero"), "J2_noNc": ("yes", "zero"), "exact_free": ("no", "free")}


def split(groups, excluded):
    return np.flatnonzero(~np.isin(groups, excluded)), np.flatnonzero(np.isin(groups, excluded))


def comparison_columns(parent, child):
    norm = np.linalg.norm(parent, axis=0)
    denom = norm * np.linalg.norm(child, axis=0)
    cosine = np.sum(parent*child, axis=0)/np.maximum(denom, 1e-16)
    drift = np.linalg.norm(child-parent, axis=0)/np.maximum(norm, 1e-16)
    stable = np.min(cosine) >= .7 and np.max(drift) <= .75
    return dict(cosine_eff=cosine[0], cosine_flow=cosine[1], drift_eff=drift[0], drift_flow=drift[1], stable=stable)


def prepare_folds(ids, w, raw, target, out):
    """Fit the full output block once. Multioutput Ridge and KNN are separable by output."""
    groups, cycles = ids.engine.to_numpy(), ids.cycle.to_numpy()
    results = {}
    audit = []
    signals = []
    for outer in ENGINES:
        train, held = split(groups, [outer])
        tr, vo = crossfit_reference(w, raw, groups, cycles, train, held)
        model = AffineResponse.train(w[train], target[train], tr)
        errors_by_inner, children = [], []
        center = model.state_scale.mean_
        lo, hi = model.state_scale.transform(target[train]).min(0), model.state_scale.transform(target[train]).max(0)
        for inner in ENGINES[ENGINES != outer]:
            fit, _ = split(groups, [outer, inner])
            val = np.flatnonzero(groups == inner)
            assert not np.isin(held, np.r_[fit, val]).any()
            assert np.unique(groups[fit]).size == 4 and len(np.intersect1d(fit, val)) == 0
            cr, cv = crossfit_reference(w, raw, groups, cycles, fit, val)
            child = AffineResponse.train(w[fit], target[fit], cr)
            errors_by_inner.append(child.predict(w[val], target[val]) - cv)
            early = fit[cycles[fit] <= 10]
            sc, ref = healthy.fit_reference(w, raw, early)
            child_nc = ref.predict(sc.transform(w[held]))[:, NC]
            child_nc += child.predict(w[held], np.broadcast_to(center, (len(held), 2)))[:, NC]
            children.append((child.native_sensitivity(w[held]), child_nc))
            audit.append(dict(outer=int(outer), inner=int(inner), n_fit=len(fit), n_cov=len(val),
                              n_inner_early=len(early), n_outer_fit=len(train), n_outer_held=len(held),
                              n_outer_early=int(np.sum(cycles[train] <= 10)),
                              train_engines="|".join(map(str, np.unique(groups[fit])))))
        cov = covariance(np.concatenate(errors_by_inner), model.output_scale.scale_)
        offsets = offset_truth(ids.iloc[held])[SELECT_SCENARIOS]
        observed = np.broadcast_to(vo, (len(offsets), *vo.shape)).copy()
        observed[:, :, NC] += offsets * raw[held, NC]
        # FoldObservations only needs this common schema, including the native health Jacobian.
        model.y_scale, model.r_scale = model.state_scale, model.output_scale
        setup = FoldObservations(model, observed, w[held], raw[held] - vo, cov, children)
        results[outer] = held, offsets, lo, hi, setup
        # Marginal standardization keeps channel names. Joint whitening mixes sensors.
        marginal_sd = setup.sd * np.sqrt(np.diag(cov["shrink"]))
        slopes = setup.h / marginal_sd[None, :, None]
        for j, name in enumerate((*SENSORS, *VIRTUAL)):
            signals.append(dict(engine=int(outer), sensor=name, residual_error_sd=marginal_sd[j],
                                signed_eff_median=np.median(slopes[:, j, 0]),
                                signed_flow_median=np.median(slopes[:, j, 1]),
                                rms_eff=np.sqrt(np.mean(slopes[:, j, 0]**2)),
                                rms_flow=np.sqrt(np.mean(slopes[:, j, 1]**2))))
    pd.DataFrame(signals).to_csv(out / "weighted_channel_slopes.csv", index=False)
    pd.DataFrame(audit).to_csv(out / "fold_audit.csv", index=False)
    return results


def diagnostics(tags, setup, rows, channels, a, g, white, unit):
    base = geometry(a, g, "known")
    rows_by_mode = []
    children = []
    kinds = ("known", "free_offset") if tags["drop_Nc"] == "no" else ("known",)
    for mode in kinds:
        geo = base if mode == "known" else geometry(a, g, mode)
        rows_by_mode.append(dict(**tags, mode=mode, **design_fields(geo), **information_fields(geo, base),
                                 **noise_fields(geo, base, setup.scale), lambda_min=geo.s[-1]**2))
        assert geo.rank == 2 and geo.weights is not None
        for j, (derivative, nc) in enumerate(setup.kids):
            raw = (white @ (derivative[rows][:, channels, :]*setup.scale[None, None, :])).reshape(-1, 2)
            offset = np.outer(nc[rows], unit*.001).ravel()
            child = geometry(raw, offset, mode)
            response = geo.weights @ raw
            children.append(dict(**tags, mode=mode, fit_index=j, **comparison_columns(geo.eff, child.eff),
                                 flow_to_eff=response[0, 1], eff_to_flow=response[1, 0]))
    return rows_by_mode, children


def prediction_rows(tags, result, beta, offsets, scale, center, actual, lo, hi, label):
    values = result*scale + center
    on_bound = active_box(result, lo, hi)
    for j, (level, seed) in enumerate(SCENARIO_TAGS):
        yield dict(**tags, inversion=label, offset_sd_pct=level, seed=seed, true_offset=offsets[j],
                   estimated_offset=beta[j]*.001, offset_boundary=abs(beta[j]) >= MAX_BETA - 1e-6,
                   health_boundary=bool(on_bound[j]), severe_flow=bool(actual[1] <= -.04),
                   true_eff=actual[0], true_flow=actual[1], pred_eff=values[j, 0], pred_flow=values[j, 1])


def replay_archive(pred, out):
    path = HERE / "ARCHIVED_A_REPLAY.csv.gz"
    if not path.exists():
        archive_dir = WORK / "b2_mathematical_framework"
        path = archive_dir / "predictions_by_flight.csv.gz"
    historic = pd.read_csv(path, usecols=["engine", "cycle", "budget", "weight", "method",
                                        "offset_sd_pct", "seed", "pred_eff", "pred_flow"])
    keys = ["engine", "cycle", "budget", "offset_sd_pct", "seed"]
    hist = historic["offset_sd_pct"].isin(PROTOCOL["offset_sd_percent"])
    summary = {}
    for method, (drop, inversion) in PREVIOUS_METHODS.items():
        prev = historic.loc[hist & historic.weight.eq("shrink") & historic.method.eq(method)]
        current = pred.query("variant == 'A' and drop_Nc == @drop and inversion == @inversion")
        joined = current.merge(prev, on=keys, suffixes=("", "_archive"), validate="one_to_one")
        assert len(joined) == len(current) == len(prev)
        cols = ["pred_eff", "pred_flow"]
        difference = joined[cols].to_numpy() - joined[[f"{axis}_archive" for axis in cols]].to_numpy()
        np.testing.assert_allclose(difference, 0., rtol=0., atol=3e-7 if method == "exact_free" else 1e-10)
        summary[method] = dict(rows=len(joined), max_abs_difference=float(np.abs(difference).max()))
    (out / "baseline_replay.json").write_text(json.dumps(summary, indent=2) + "\n")


def main(source, out):
    ids, w, measured, truth, virtual, _, _, _ = read(source)
    raw = np.column_stack((measured, virtual[list(VIRTUAL)]))
    choices = fixed_choices(ids)
    folds = prepare_folds(ids, w, raw, truth, out)
    pred, information, stability = [], [], []
    for engine, (held, offset, lo, hi, setup) in folds.items():
        flight_cycles = ids.cycle.to_numpy()[held]
        for cycle in np.unique(flight_cycles):
            all_rows = np.flatnonzero(flight_cycles == cycle)
            selected = np.searchsorted(held, choices[(engine, cycle)])
            assert len(all_rows) == 64 and len(selected) == 8 and np.isin(selected, all_rows).all()
            case = truth[held[all_rows[0]]]
            assert np.all(truth[held[all_rows]] == case)
            for budget, rows in ((8, selected), (64, all_rows)):
                for variant, signals in VARIANTS.items():
                    full = np.array([*range(len(SENSORS)), *(len(SENSORS)+VIRTUAL.index(s) for s in signals)])
                    for drop, channels in (("no", full), ("yes", full[full != NC])):
                        assert ((NC in channels) == (drop == "no"))
                        tags = dict(engine=int(engine), cycle=int(cycle), budget=budget, variant=variant, drop_Nc=drop)
                        a, g, d, x, white, unit = setup.matrices(rows, channels, "shrink")
                        q, child = diagnostics(tags, setup, rows, channels, a, g, white, unit)
                        information.extend(q)
                        stability.extend(child)
                        profile = Profile(a, g, d, x, lo, hi)
                        current_offsets = offset[:, all_rows[0]]
                        beta = np.zeros(len(x)) if drop == "no" else np.full(len(x), np.nan)
                        if drop == "yes":
                            np.testing.assert_array_equal(x, np.broadcast_to(x[0], x.shape))
                            one = Profile(a, g, d, x[:1], lo, hi).known()
                            z0 = np.broadcast_to(one, (len(x), 2))
                        else:
                            z0 = profile.known()
                        pred.extend(prediction_rows(tags, z0, beta, current_offsets, setup.scale, setup.mean,
                                                    case, lo, hi, "zero"))
                        if drop == "no":
                            z, beta = profile.exact(0.)
                            pred.extend(prediction_rows(tags, z, beta, current_offsets, setup.scale, setup.mean,
                                                        case, lo, hi, "free"))
        print(f"Engine {engine}: 65 Flüge ausgewertet", flush=True)
    table = pd.DataFrame(pred)
    assert len(table) == 152100 and np.isfinite(table[["pred_eff", "pred_flow"]]).all().all()
    replay_archive(table, out)
    options = dict(index=False, compression={"method": "gzip", "mtime": 0})
    table.to_csv(out / "oracle_predictions.csv.gz", **options)
    pd.DataFrame(information).to_csv(out / "oracle_geometry.csv.gz", **options)
    pd.DataFrame(stability).to_csv(out / "oracle_inner_geometry.csv.gz", **options)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--h5", type=Path, required=True)
    cli.add_argument("--out", type=Path, default=HERE)
    args = cli.parse_args()
    main(args.h5, args.out)
