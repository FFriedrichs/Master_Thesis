"""Noise-aware local information and Monte Carlo inversion from Phase 1 HBTF data."""

import argparse
from dataclasses import dataclass
import hashlib
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import block_diag, solve_triangular
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
PHASE1 = HERE.parent / "b2_operating_identifiability"
SENSORS = ("T24_degR", "T30_degR", "T48_degR", "P24_psia", "Ps30_psia", "Nc_rpm", "Wf_lbm_s")
TARGETS = ("eff", "flow")
ALL = tuple(range(len(SENSORS)))
NO_NC = tuple(i for i in ALL if i != 5)
Z95 = 1.959963984540054
SEED = 420205
DRAWS = 1000
LIMIT = .04
NOISE_LEVELS_PCT = (.01, .05, .1, .25, .5, 1.)
KEY_CASES = {"nominal": (0., 0.)}
for amount in (1, 3):
    KEY_CASES.update({f"eff_{amount}": (-amount/100, 0.), f"flow_{amount}": (0., -amount/100),
                      f"both_{amount}": (-amount/100, -amount/100)})
FOCUS = ("REF", "REISE_M07", "BODEN")


@dataclass(frozen=True)
class Archive:
    nominal: dict
    jac: dict
    responses: dict
    exclusions: list

    @property
    def points(self):
        return tuple(self.nominal)


@dataclass(frozen=True)
class Noise:
    name: str
    sd_pct: tuple
    corr: np.ndarray
    offset_sd_pct: float = 0.
    fixed_offset_pct: tuple = (0.,) * len(SENSORS)

    def within(self, select):
        sd = np.array(self.sd_pct)[list(select)] / 100
        return self.corr[np.ix_(select, select)] * np.outer(sd, sd)

    def covariance(self, n, select):
        # A persistent relative offset has one draw per sensor for an entire group.
        independent = np.kron(np.eye(n), self.within(select))
        shared = np.kron(np.ones((n, n)), (self.offset_sd_pct/100)**2*np.eye(len(select)))
        return independent + shared

    def mean(self, n, select):
        return np.tile(np.array(self.fixed_offset_pct)[list(select)] / 100, n)


def noise_models():
    eye = np.eye(len(SENSORS))
    scenarios = {f"iid_{v:g}": Noise(f"iid_{v:g}", (v,)*len(SENSORS), eye)
                 for v in NOISE_LEVELS_PCT}
    unequal = (.08, .10, .15, .12, .20, .04, .15)
    corr = block_diag(np.full((3, 3), .6) + .4*np.eye(3), np.array([[1., .5], [.5, 1.]]), np.eye(2))
    other = (
        Noise("hetero", unequal, eye),
        Noise("hetero_corr", unequal, corr),
        Noise("equal_corr", (.1,)*7, corr),
        Noise("persistent_0.1", (.1,)*7, eye, .1),
        Noise("persistent_0.25", (.1,)*7, eye, .25),
        Noise("fixed_nc_ps30", (.1,)*7, eye, fixed_offset_pct=(0., 0., 0., 0., -.1, .1, 0.)),
    )
    scenarios.update({n.name: n for n in other})
    for sd in (.01, .025, .05, .10, .20, .50, 1., 2., 5.):
        levels = [.1]*len(SENSORS)
        levels[5] = sd
        name = f"nc_{sd:g}"
        scenarios[name] = Noise(name, tuple(levels), eye)
    return scenarios


def read_archive(path):
    runs = pd.read_csv(path / "simulation_runs.csv")
    table = pd.read_csv(path / "jacobian_by_operating_point.csv")
    nominal, jac, responses, exclusions = {}, {}, {}, []
    for point, block in table.groupby("point", sort=False):
        assert len(block) == len(SENSORS) and block["step"].eq(.001).all()
        block = block.set_index("sensor").loc[list(SENSORS)]
        nominal[point] = block["nominal"].to_numpy()
        jac[point] = {branch: block[[f"{branch}_{target}" for target in TARGETS]].to_numpy()
                      for branch in ("central", "minus", "plus")}
        np.testing.assert_allclose(jac[point]["central"], (jac[point]["minus"] + jac[point]["plus"])/2,
                                   rtol=0, atol=1e-14)
        local = runs[runs["point"].eq(point)]
        for label, truth in KEY_CASES.items():
            factors = local["factor_eff"].eq(1+truth[0]) & local["factor_flow"].eq(1+truth[1])
            phase = local["phase"].eq("nominal" if label == "nominal" else "degradation")
            if point == "REF" and label in ("eff_1", "flow_1"):
                phase = local["phase"].eq("step") & local["step"].eq(.01)
            selected = local[factors & phase]
            assert len(selected) == 1, (point, label, len(selected))
            row = selected.iloc[0]
            if not row["valid"]:
                exclusions.append(dict(point=point, case=label, reason=row["error"]))
                continue
            response = (row[list(SENSORS)].to_numpy(dtype=float)-nominal[point])/nominal[point]
            if label == "nominal":
                np.testing.assert_allclose(response, 0, atol=1e-13)
            responses[point, label] = response
    assert len(nominal) == 9 and len(responses) == 62
    return Archive(nominal, jac, responses, exclusions)


def stacked(archive, points, branch, selection):
    return np.vstack([archive.jac[point][branch][list(selection)] for point in points])


def whiten(chol, values):
    return solve_triangular(chol, values, lower=True, check_finite=False)


def information(j, covariance):
    jw = whiten(np.linalg.cholesky(covariance), j)
    _, s, vh = np.linalg.svd(jw, full_matrices=False)
    assert np.linalg.matrix_rank(jw) == len(TARGETS)
    cov = (vh.T / s**2) @ vh
    sd = np.sqrt(np.diag(cov))
    ef, ev = np.linalg.eigh(cov)
    major_direction = ev[:, -1]
    fisher = jw.T @ jw
    return dict(sigma_max=s[0], sigma_min=s[1], condition=s[0]/s[1],
                fisher_ee=fisher[0,0], fisher_ef=fisher[0,1], fisher_ff=fisher[1,1],
                cov_ee_pp2=1e4*cov[0,0], cov_ef_pp2=1e4*cov[0,1], cov_ff_pp2=1e4*cov[1,1],
                sd_eff_pp=100*sd[0], sd_flow_pp=100*sd[1],
                error_correlation=cov[0,1]/np.prod(sd), joint95_major_pp=100*np.sqrt(chi2.ppf(.95, 2)*ef[1]),
                joint95_minor_pp=100*np.sqrt(chi2.ppf(.95, 2)*ef[0]),
                joint95_angle_deg=np.degrees(np.arctan2(major_direction[1], major_direction[0])) % 180,
                joint95_area_pp2=1e4*np.pi*chi2.ppf(.95, 2)*np.sqrt(np.linalg.det(cov))), jw


def design_groups(points):
    yield from ((point, (point,), "single") for point in points)
    yield from (("+".join(pair), pair, "pair") for pair in combinations(points, 2))
    yield "all9", points, "all_points"
    for n in (2, 9):
        yield from ((f"{point}x{n}", (point,)*n, "repeat") for point in points)


def theory(archive, noises, out):
    basic, ablation, multi, weighted = [], [], [], []
    for noise in noises.values():
        np.linalg.cholesky(noise.within(ALL))
    local_names = [name for name in noises if not name.startswith("nc_") and not name.startswith("fixed_")]
    for point, noise_name in product(archive.points, local_names):
        noise = noises[noise_name]
        for branch in (("central", "minus", "plus") if point == "REF" else ("central",)):
            result, jw = information(archive.jac[point][branch], noise.covariance(1, ALL))
            label = dict(point=point, noise=noise_name, branch=branch)
            basic.append(dict(**label, **result))
            weighted.extend(dict(**label, sensor=s, weighted_eff=row[0], weighted_flow=row[1])
                            for s, row in zip(SENSORS, jw))
    for point, noise_name in product(archive.points, noises):
        if noise_name.startswith(("persistent_", "fixed_")):
            continue
        noise = noises[noise_name]
        j = archive.jac[point]["central"]
        full, _ = information(j, noise.covariance(1, ALL))
        for dropped, selection in [("none", ALL)] + [(SENSORS[i], tuple(k for k in ALL if k!=i)) for i in ALL]:
            result, _ = information(j[list(selection)], noise.covariance(1, selection))
            ablation.append(dict(point=point, noise=noise_name, dropped=dropped,
                                 sd_eff_inflation=result["sd_eff_pp"]/full["sd_eff_pp"],
                                 sd_flow_inflation=result["sd_flow_pp"]/full["sd_flow_pp"],
                                 joint95_area_inflation=result["joint95_area_pp2"]/full["joint95_area_pp2"], **result))
    for group, points, group_type in design_groups(archive.points):
        for noise_name, selection in product(
            ("iid_0.1", "hetero_corr", "persistent_0.1", "persistent_0.25", "fixed_nc_ps30"), (ALL, NO_NC)
        ):
            noise = noises[noise_name]
            c = noise.covariance(len(points), selection)
            j = stacked(archive, points, "central", selection)
            result, jw = information(j, c)
            chol = np.linalg.cholesky(c)
            expected_bias = 100*np.linalg.pinv(jw) @ whiten(chol, noise.mean(len(points), selection))
            multi.append(dict(group=group, group_type=group_type, points="|".join(points), n_points=len(points),
                              noise=noise_name, sensors="all" if selection==ALL else "no_Nc",
                              sigma_min_per_sqrt_n=result["sigma_min"]/np.sqrt(len(points)),
                              expected_fixed_bias_eff_pp=expected_bias[0],
                              expected_fixed_bias_flow_pp=expected_bias[1], **result))
    base = next(row for row in basic if (row["point"], row["noise"], row["branch"]) == ("REF", "iid_0.1", "central"))
    np.testing.assert_allclose([base["sd_eff_pp"], base["sd_flow_pp"]], [.100, .428], atol=.0005, rtol=0)
    for filename, rows in (("parameter_uncertainty.csv", basic), ("noise_sensor_ablation.csv", ablation),
                           ("multipoint_uncertainty.csv", multi), ("weighted_jacobians.csv", weighted)):
        pd.DataFrame(rows).to_csv(out/filename, index=False)


def fit_box(y, x, lower, upper):
    """Solve each rank-two WLS problem over a box by comparing the interior and its four edges."""
    beta = y @ np.linalg.pinv(x).T
    if lower is None:
        return beta, np.sum((y-beta@x.T)**2, axis=1)
    inside = np.all((beta >= lower) & (beta <= upper), axis=1)
    best = beta.copy()
    loss = np.where(inside, np.sum((y-beta@x.T)**2, axis=1), np.inf)
    for fixed, free in ((0, 1), (1, 0)):
        for edge in (lower[fixed], upper[fixed]):
            trial = np.empty_like(beta)
            trial[:,fixed] = edge
            free_column = x[:,free]
            trial[:,free] = np.clip((y-edge*x[:,fixed]) @ free_column / (free_column @ free_column),
                                     lower[free], upper[free])
            error = np.sum((y-trial@x.T)**2, axis=1)
            use = error < loss
            best[use], loss[use] = trial[use], error[use]
    return best, loss


def model_set(y, central, minus, plus):
    """Return estimates, local untruncated standard errors, and box-hit flags."""
    lower = np.full(2,-LIMIT)
    upper = np.full(2,LIMIT)
    zero = np.zeros(2)
    for name, lo, hi in (("A_free", None, None), ("A_signed", lower, upper), ("A_deg", lower, zero),
                          ("B_deg", lower, zero)):
        matrix = minus if name=="B_deg" else central
        fit, _ = fit_box(y, matrix, lo, hi)
        sd = np.sqrt(np.diag(np.linalg.pinv(matrix) @ np.linalg.pinv(matrix).T))
        hit = np.zeros(len(y), dtype=bool) if lo is None else boundary_hit(fit, lo, hi)
        yield name, fit, np.broadcast_to(sd, fit.shape), hit
    best, error = None, np.full(len(y), np.inf)
    sd = np.zeros((len(y),2))
    for signs in product((-1, 1), repeat=2):
        negative = np.array(signs) < 0
        matrix = np.where(negative, minus, plus)
        lo, hi = np.where(negative, lower, zero), np.where(negative, zero, upper)
        trial, loss = fit_box(y, matrix, lo, hi)
        use = loss < error
        if best is None:
            best = trial.copy()
        p = np.linalg.pinv(matrix)
        best[use], error[use], sd[use] = trial[use], loss[use], np.sqrt(np.diag(p@p.T))
    yield "B_signed", best, sd, boundary_hit(best, lower, upper)


def boundary_hit(fit, lower, upper):
    return (np.isclose(fit, lower, rtol=0, atol=1e-8) | np.isclose(fit, upper, rtol=0, atol=1e-8)).any(axis=1)


def paired_seed(group, case):
    # Reuse the standard-normal draw for covariance and sensor sensitivity comparisons.
    digest = hashlib.sha256(f"{group}/{case}".encode()).digest()
    return int.from_bytes(digest[:4], "little") ^ SEED


def mc_design(archive):
    groups = {name: points for name, points, _ in design_groups(archive.points)}
    settings = {}
    def add(group, noise_names, selections=(ALL,), labels=tuple(KEY_CASES)):
        points = groups[group]
        for noise, selection, label in product(noise_names, selections, labels):
            if all((point, label) in archive.responses for point in points):
                settings[group, noise, selection, label] = points
    for point in archive.points:
        add(point, ("iid_0.01", "iid_0.1", "iid_0.5", "iid_1"))
    targeted = ("nominal", "eff_3", "flow_3", "both_3")
    for point in FOCUS:
        add(point, ("iid_0.1", "hetero_corr", "nc_1"), (ALL, NO_NC), targeted)
    for group in ("REF+REISE_M07", "REF+STEIG_MITTEL", "BODEN+REISE_M07",
                  "REFx2", "REISE_M07x2", "all9", "REFx9", "REISE_M07x9"):
        add(group, ("iid_0.1", "persistent_0.1", "fixed_nc_ps30"), (ALL, NO_NC), targeted)
    return settings


def metrics(fit, true, sd, hit, n):
    for i, target in enumerate(TARGETS):
        good = np.isfinite(fit[:,i])
        x = fit[good,i]
        s = sd[good,i]
        error = 100*(x-true[i])
        inactive = true[i]==0
        other_active = true[1-i]!=0
        valid_ci = np.isfinite(s)
        ci_error = error[valid_ci]
        half_width = 100*Z95*s[valid_ci]
        yield dict(target=target, actual_pp=100*true[i], n=n, n_success=len(error), failure_fraction=1-len(error)/n,
                   mae_pp=np.mean(abs(error)) if len(error) else np.nan,
                   rmse_pp=np.sqrt(np.mean(error**2)) if len(error) else np.nan,
                   bias_pp=np.mean(error) if len(error) else np.nan,
                   sd_error_pp=np.std(error, ddof=1) if len(error)>1 else np.nan,
                   q025_error_pp=np.quantile(error,.025) if len(error) else np.nan,
                   q975_error_pp=np.quantile(error,.975) if len(error) else np.nan,
                   q95_abs_error_pp=np.quantile(abs(error),.95) if len(error) else np.nan,
                   coverage95=np.mean(abs(ci_error)<=half_width) if len(half_width) else np.nan,
                   interval95_mean_width_pp=2*np.mean(half_width) if len(half_width) else np.nan,
                   n_ci=len(half_width),
                   cross_target_mae_pp=np.mean(abs(error)) if len(error) and inactive and other_active else np.nan,
                   cross_target_bias_pp=np.mean(error) if len(error) and inactive and other_active else np.nan,
                   wrong_sign_fraction=np.mean(x*true[i]<-1e-10*abs(true[i])) if len(error) and not inactive else np.nan,
                   active_near_zero_fraction=np.mean(abs(x)<=1e-8) if len(error) and not inactive else np.nan,
                   spurious_inactive_gt_0p1pp=np.mean(abs(x)>.001) if len(error) and inactive else np.nan,
                   boundary_hit_fraction=np.mean(hit[good]) if len(error) else np.nan)


def monte_carlo(archive, noises, out):
    settings = mc_design(archive)
    scenario_rows, summary = [], []
    methods = ("A_free", "A_signed", "A_deg", "B_deg", "B_signed")
    raw = {"estimates": [], "noise_free_estimates": []}
    for idx, ((group, noise_name, selection, label), points) in enumerate(settings.items()):
        model = noises[noise_name]
        indices = np.concatenate([np.array(selection)+7*i for i in range(len(points))])
        covariance = model.covariance(len(points), ALL)
        chol = np.linalg.cholesky(covariance[np.ix_(indices,indices)])
        seed = paired_seed(group, label)
        # Generate the complete seven-sensor error before dropping rows for matched comparisons.
        normal = np.random.default_rng(seed).standard_normal((DRAWS, len(points)*7))
        perturbation = (normal @ np.linalg.cholesky(covariance).T + model.mean(len(points), ALL))[...,indices]
        response = np.concatenate([archive.responses[point, label] for point in points])[indices]
        true = np.array(KEY_CASES[label])
        branches = [whiten(chol, stacked(archive, points, b, selection)) for b in ("central", "minus", "plus")]
        info = dict(scenario_id=idx, group=group, points="|".join(points), n_points=len(points), case=label,
                    noise=noise_name, sensors="all" if selection==ALL else "no_Nc", seed=seed,
                    eff_factor=1+true[0], flow_factor=1+true[1])
        scenario_rows.append(info)
        for stage, observed in (("noise_free", response[None,:]), ("monte_carlo", response+perturbation)):
            yw = whiten(chol, observed.T).T
            saved = []
            for name, fit, sd, boundary in model_set(yw, *branches):
                saved.append(fit.astype(np.float32))
                summary.extend(dict(**info, stage=stage, method=name, **row)
                               for row in metrics(fit, true, sd, boundary, len(observed)))
            raw["estimates" if stage=="monte_carlo" else "noise_free_estimates"].append(np.stack(saved))
    pd.DataFrame(scenario_rows).to_csv(out/"monte_carlo_scenarios.csv", index=False)
    pd.DataFrame(summary).to_csv(out/"inverse_estimation_metrics.csv", index=False)
    # Independent row partitions allow small files and define how to decode every array axis.
    for index, ids in enumerate(np.array_split(np.arange(len(scenario_rows)), 3), start=1):
        np.savez_compressed(out/f"monte_carlo_estimates_{index}.npz", scenario_ids=ids, methods=methods,
                            targets=TARGETS, **{k: np.stack([array[i] for i in ids]) for k,array in raw.items()})
    pd.DataFrame(archive.exclusions).to_csv(out/"excluded_truth_cases.csv", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=PHASE1)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    data = read_archive(args.archive)
    noises = noise_models()
    pd.DataFrame([dict(name=n.name, **{f"sd_pct_{s}": v for s,v in zip(SENSORS,n.sd_pct)},
                       within_correlation=json.dumps(n.corr.tolist()), offset_sd_pct=n.offset_sd_pct,
                       fixed_offset_pct=json.dumps(n.fixed_offset_pct)) for n in noises.values()]
                 ).to_csv(args.out/"noise_scenarios.csv",index=False)
    theory(data, noises, args.out)
    monte_carlo(data, noises, args.out)
    config = dict(seed=SEED, draws=DRAWS, factor_delta_bounds=[-LIMIT,LIMIT], degradation_bounds=[-LIMIT,0],
                  sensors=SENSORS, hpc_parameters=("s_eff", "s_Wc"), normalizing_nominal="Phase 1 per point",
                  sha256={name: hashlib.sha256((args.archive/name).read_bytes()).hexdigest() for name in
                          ("simulation_runs.csv", "jacobian_by_operating_point.csv")})
    (args.out/"study_config.json").write_text(json.dumps(config,indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
