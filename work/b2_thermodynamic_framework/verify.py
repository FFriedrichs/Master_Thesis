"""Numerically check thermodynamic derivatives, inverse objectives, tables and no-Nc invariance."""
import argparse
import json
from pathlib import Path
from itertools import product

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from development import HERE, VIRTUAL, read, fixed_choices
from common import NC, SENSORS
from linear_information import geometry
from oracle_pilot import prepare_folds, VARIANTS, SCENARIO_TAGS
from profile_inverse import Profile
from thermo import KAPPA, log_chain, states, variable_cp


def check_formulas():
    v = np.log([350., 150e3, 80., .89, 15.])
    matrix = log_chain(v, np.eye(5))

    def formula(z):
        t, p, m, eta, ratio = np.exp(z)
        out = t*(1 + (ratio**KAPPA - 1)/eta)
        proxies = states(t, out, p, ratio*p, m, 10000.)
        return np.log([out, p*ratio, proxies["W25_corr_kg_s"], proxies["HPC_power_MW"], proxies["work_kJ_kg"]])

    h = 1e-5
    finite = np.column_stack([(formula(v+h*i)-formula(v-h*i))/(2*h) for i in np.eye(5)])
    np.testing.assert_allclose(matrix, finite, atol=1e-9, rtol=0.)
    h_actual, eta = variable_cp(np.array([350.]), np.array([750.]), np.array([15.]))
    assert 400*1005 < h_actual.item() and 0 < eta.item() < 1
    return float(np.max(np.abs(matrix-finite)))


def check_scenarios(table):
    full_index = ["engine", "cycle", "budget", "variant", "drop_Nc", "inversion", "offset_sd_pct", "seed"]
    assert table.set_index(full_index).index.is_unique
    assert len(table[["engine", "cycle"]].drop_duplicates()) == 390
    spreads = table.query("drop_Nc=='yes'").groupby(full_index[:6])[["pred_eff", "pred_flow"]].nunique()
    assert spreads.eq(1).all().all()
    offset_scope = ["engine", "cycle", "offset_sd_pct", "seed"]
    assert table.groupby(offset_scope).true_offset.nunique().eq(1).all()
    return len(spreads)


def check_metrics(frame, out):
    metrics = pd.read_csv(out / "inverse_by_engine.csv").query("group=='all'")
    keys = ["engine", "variant", "drop_Nc", "inversion", "budget", "offset_sd_pct"]
    largest = 0.
    for target in ("eff", "flow"):
        rows = frame.copy()
        err = 100*(rows[f"pred_{target}"].to_numpy()-rows[f"true_{target}"].to_numpy())
        rows["abs"], rows["quad"], rows["error"] = np.abs(err), err**2, err
        independent = rows.groupby(keys).agg(abs=("abs", "mean"), quad=("quad", "mean"), error=("error", "mean"))
        sign = metrics.loc[metrics.target.eq(target)].set_index(keys).loc[independent.index]
        wanted = np.column_stack((independent["abs"], np.sqrt(independent.quad), independent.error))
        diff = np.abs(sign[["mae_pp", "rmse_pp", "bias_pp"]].to_numpy()-wanted)
        np.testing.assert_allclose(diff, 0., rtol=0., atol=1e-12)
        largest = max(largest, float(diff.max()))
    return dict(rows=len(metrics), maximum_error_pp=largest)


def check_profile(source, out):
    ids, w, raw, target, virtual, _, _, _ = read(source)
    raw = np.column_stack((raw, virtual[list(VIRTUAL)]))
    choices = fixed_choices(ids)
    folds = prepare_folds(ids, w, raw, target, out)
    records = []
    for (engine, slot), budget, variant in product(((1, 0), (5, -1), (6, -1)), (8, 64), VARIANTS):
        held, _, lo, hi, setup = folds[engine]
        cycles = ids.cycle.to_numpy()[held]
        cycle = sorted(np.unique(cycles))[slot]
        rows = (np.flatnonzero(cycles == cycle) if budget == 64 else np.searchsorted(held, choices[(engine, cycle)]))
        channels = np.array([*range(len(SENSORS)), *(len(SENSORS)+VIRTUAL.index(s) for s in VARIANTS[variant])])
        a, g, d, x, _, _ = setup.matrices(rows, channels, "shrink")
        prof = Profile(a, g, d, x, lo, hi)
        z, b = prof.exact(0.)
        direct = geometry(a, g, "free_offset")
        schur = a.T@a - np.outer(a.T@g, a.T@g)/(g@g)
        np.testing.assert_allclose(schur, direct.info, rtol=1e-8, atol=1e-7)
        for scenario in (0, len(SCENARIO_TAGS)-1):
            def residual(v):
                return a@v[:2] + v[2]*(g+d@v[:2])-x[scenario]

            current = np.r_[z[scenario], b[scenario]]
            fits = [least_squares(residual, np.r_[(lo+hi)/2, guess], bounds=(np.r_[lo, -50.], np.r_[hi, 50.]),
                                  ftol=1e-12, xtol=1e-12, gtol=1e-12)
                    for guess in (-30., 0., 30.)]
            best = min(float(s.fun@s.fun) for s in fits if s.success)
            residual_profile = residual(current)
            objective = float(residual_profile@residual_profile)
            relative = abs(objective-best)/max(best, 1.)
            assert relative < 1e-7
            records.append(dict(engine=engine, cycle=cycle, budget=budget, variant=variant, scenario=scenario,
                                profile_objective=objective, least_squares_objective=best, relative_gap=relative))
    pd.DataFrame(records).to_csv(out / "solver_verification.csv", index=False)
    return dict(n_cases=len(records), maximum_relative_objective_gap=max(r["relative_gap"] for r in records))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--h5", type=Path, required=True)
    cli.add_argument("--out", type=Path, default=HERE)
    args = cli.parse_args()
    raw = pd.read_csv(args.out / "oracle_predictions.csv.gz")
    report = dict(thermodynamic_max_derivative_gap=check_formulas(), invariant_noNc_flights=check_scenarios(raw),
                  metrics=check_metrics(raw, args.out), profile=check_profile(args.h5, args.out))
    (args.out / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
