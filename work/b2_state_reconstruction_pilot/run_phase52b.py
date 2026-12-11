"""Cross-fit two physical-state predictors and test a dependency-aware LOEO inversion."""
import argparse
from contextlib import contextmanager
from dataclasses import dataclass
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import lsq_linear

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
PHASE52A = WORK / "b2_thermodynamic_framework"
# The historical development module adds the reference and inverse implementation paths.
sys.path.insert(0, str(PHASE52A))
from development import fixed_choices, read
from common import ENGINES, NC, SENSORS, healthy
from inverse import covariance
from profile_inverse import Profile, active_box
from response import AffineResponse

from reconstruction import StateModel

CFG = json.loads((HERE / "protocol.json").read_text())
NAMES = ("Ridge", "MLP")
MEASURED = [name for j, name in enumerate(SENSORS) if j != NC]
PS = MEASURED.index("Ps30")
N = len(MEASURED)
BUDGETS = (8, 64)
GZIP = {"method": "gzip", "mtime": 0}


@dataclass
class Reconstruction:
    absolute: np.ndarray
    residual: np.ndarray
    jac: np.ndarray
    healthy_absolute: np.ndarray


class FoldBank:
    def __init__(self, ids, w, measured, virtual):
        self.ids, self.w, self.x, self.q = ids, w, measured, virtual
        self.groups, self.cycles = ids.engine.to_numpy(), ids.cycle.to_numpy()
        self.references, self.samples, self.stages, self.augmented = {}, {}, {}, {}
        self.audit = []
        self.gradient_audit = []
        self.fit_audit = []
        self.calibration_audit = []

    def rows(self, engines):
        return np.flatnonzero(np.isin(self.groups, engines))

    @contextmanager
    def hide_virtual(self, rows):
        original = self.q[rows].copy()
        self.q[rows] = np.nan
        try:
            yield
        finally:
            self.q[rows] = original

    def healthy(self, scope, rows, stream):
        if (scope, stream) not in self.references:
            idx = self.rows(scope)
            early = idx[self.cycles[idx] <= CFG["reconstruction"]["healthy_reference"]["first_cycles"]]
            assert len(np.unique(self.groups[early])) == len(scope)
            source = self.x if stream == "measured" else self.q
            self.references[scope, stream] = healthy.fit_reference(self.w, source, early)
        scaler, model = self.references[scope, stream]
        return model.predict(scaler.transform(self.w[rows]))

    def residual(self, scope, rows, stream):
        source = self.x if stream == "measured" else self.q
        return source[rows] - self.healthy(scope, rows, stream)

    def omission(self, scope, engine):
        return tuple(v for v in scope if v != engine)

    def training(self, scope, stream):
        if (scope, stream) not in self.samples:
            frames = [(self.rows([engine]), self.omission(scope, engine)) for engine in scope]
            values = np.concatenate([self.residual(use, rows, stream) for rows, use in frames])
            np.testing.assert_array_equal(np.concatenate([rows for rows, _ in frames]), self.rows(scope))
            self.samples[scope, stream] = values
        return self.samples[scope, stream]

    def model(self, scope, name):
        if (scope, name) not in self.stages:
            rows = self.rows(scope)
            residual = self.training(scope, "measured")
            model = StateModel.train(name, self.w[rows], residual, self.x[rows, PS], self.q[rows],
                                     PS, CFG["reconstruction"]["mlp"])
            self.stages[scope, name] = model
            self.fit_audit.append(dict(engines="|".join(map(str, scope)), model=name, rows=len(rows),
                                       epochs=model.predictor.regressor.n_iter_ if name == "MLP" else 0,
                                       final_scaled_training_loss=(model.predictor.regressor.loss_
                                                                   if name == "MLP" else np.nan)))
        return self.stages[scope, name]

    def generate(self, scope, engine, name):
        key = scope, engine, name
        if key not in self.augmented:
            assert engine not in scope
            assert len(scope) >= 3
            rows = self.rows([engine])
            model = self.model(scope, name)
            ref = self.healthy(scope, rows, "measured")
            raw_ps = self.x[rows, PS]
            resid = self.x[rows] - ref
            absolute, residual, jac = model.infer(self.w[rows], resid, raw_ps, ref[:, PS])
            for column in (PS, 0) if len(scope) == 5 else ():
                step = 1e-5
                direction = np.eye(N)[column]*step
                translated_ps = step if column == PS else 0.
                high = model.infer(self.w[rows][:9], resid[:9]+direction, raw_ps[:9]+translated_ps, ref[:9, PS])[0]
                low = model.infer(self.w[rows][:9], resid[:9]-direction, raw_ps[:9]-translated_ps, ref[:9, PS])[0]
                difference = float(np.max(np.abs((high-low)/(2*step)-jac[:9, :, column])))
                assert difference < 2e-6
                self.gradient_audit.append(dict(engine=engine, model=name, input=MEASURED[column],
                                                maximum_native_derivative_error=difference))
            self.audit.append(dict(model=name, prediction_engine=engine, n_prediction_rows=len(rows),
                                   trained="|".join(map(str, scope)),
                                   n_train_rows=len(self.rows(scope)), reconstruction_fit_engines=len(scope)))
            self.augmented[key] = Reconstruction(absolute, residual, jac, absolute-residual)
        return self.augmented[key]

    def forward(self, scope, mode, target):
        rows = self.rows(scope)
        base = self.training(scope, "measured")
        if mode == "Oracle_D":
            base = np.column_stack((base, self.training(scope, "virtual")))
        if mode in NAMES:
            states = [self.generate(self.omission(scope, engine), engine, mode).residual for engine in scope]
            base = np.column_stack((base, np.concatenate(states)))
        return AffineResponse.train(self.w[rows], target[rows], base), base

    def observe(self, scope, engine, mode):
        rows = self.rows([engine])
        measured = self.residual(scope, rows, "measured")
        if mode == "Oracle_D":
            return np.column_stack((measured, self.residual(scope, rows, "virtual"))), None
        if mode in NAMES:
            reconstructed = self.generate(scope, engine, mode)
            return np.column_stack((measured, reconstructed.residual)), reconstructed
        return measured, None


@dataclass
class InnovationWeight:
    measurement_sd: np.ndarray
    state_sd: np.ndarray
    cross_slope: np.ndarray
    white: np.ndarray
    eigs: np.ndarray
    maximum_correlation_after: float

    @classmethod
    def train(cls, calibration_errors, derivatives):
        xe, qe = calibration_errors[:, :N], calibration_errors[:, N:]
        sx, sq = calibration_errors.std(axis=0, ddof=1)[:N], qe.std(axis=0, ddof=1)
        assert np.all(sx > 0) and np.all(sq > 0)
        x = xe/sx
        u = (qe - np.einsum("nqi,ni->nq", derivatives, xe))/sq
        # The conditional correction handles remaining linear dependence after the local Jacobian.
        xc, uc = x-x.mean(0), u-u.mean(0)
        beta = np.linalg.lstsq(xc, uc, rcond=1e-8)[0].T
        independent = uc-xc@beta.T
        eigenvalues, vectors = np.linalg.eigh(np.cov(independent, rowvar=False, ddof=1))
        floor = CFG["inverse"]["innovation_eigenvalue_floor"]
        white = (vectors / np.sqrt(np.maximum(eigenvalues, floor))) @ vectors.T
        corr = np.corrcoef(np.column_stack((xc, independent)), rowvar=False)[:N, N:]
        return cls(sx, sq, beta, white, eigenvalues, float(np.max(np.abs(corr))))

    def passed(self):
        return (np.isfinite(self.eigs).all() and
                self.eigs[0] >= CFG["inverse"]["innovation_relative_rank_gate"]*max(1., self.eigs[-1]))

    def adjust(self, measured, generated, jac):
        local = np.einsum("nqj,njk->nqk", jac, measured)
        level = (generated-local)/self.state_sd[None,:,None]
        remainder = level - self.cross_slope @ (measured/self.measurement_sd[None,:,None])
        return self.white @ remainder


def calibrate(bank, outer, scope, mode, target, center_model):
    errors, gradients = [], []
    for engine in scope:
        child = bank.omission(scope, engine)
        model, _ = bank.forward(child, mode, target)
        rows = bank.rows([engine])
        assert outer not in child and engine not in child and engine != outer
        bank.calibration_audit.append(dict(outer=outer, inner=engine, model=mode,
                                           fit_engines="|".join(map(str, child)),
                                           n_fit=len(bank.rows(child)), n_covariance=len(rows)))
        observation, rec = bank.observe(child, engine, mode)
        errors.append(observation - model.predict(bank.w[rows], target[rows]))
        if rec is not None:
            gradients.append(rec.jac)
    assert len(errors) == 5
    error = np.concatenate(errors)
    measured_error = error if mode == "Oracle_D" else error[:, :N]
    scales = center_model.output_scale.scale_[:measured_error.shape[1]]
    cov = covariance(measured_error, scales)["shrink"]
    white = np.linalg.solve(np.linalg.cholesky(cov), np.diag(1/scales))
    innovation = None if not gradients else InnovationWeight.train(error, np.concatenate(gradients))
    return white, innovation


def inverse_arrays(mode, model, observation, w, white, innovation, rec):
    center = model.state_scale.mean_
    baseline = model.predict(w, np.broadcast_to(center, (len(w), 2)))
    delta = (observation - baseline)[..., None]
    slope = model.native_sensitivity(w)*model.state_scale.scale_[None,None,:]
    if innovation is None:
        return white @ slope, (white @ delta)[..., 0]
    diag = innovation.adjust(slope[:, :N], slope[:, N:], rec.jac)
    obs = innovation.adjust(delta[:, :N], delta[:, N:], rec.jac)
    assert mode in NAMES
    return np.concatenate((white @ slope[:, :N], diag), axis=1), np.concatenate(
        ((white @ delta[:, :N])[..., 0], obs[..., 0]), axis=1)


def solve_flight(a, obs, lo, hi, enabled):
    design = a.reshape(-1, 2)
    values = obs.reshape(1, -1)
    singular = np.linalg.svd(design, compute_uv=False)
    threshold = CFG["inverse"]["minimum_weighted_design_ratio"]
    if not enabled or not np.isfinite(singular).all() or singular[-1] <= threshold*singular[0]:
        return np.full(2, np.nan), False, singular, False
    zero = np.zeros(len(design))
    z = Profile(design, zero, np.zeros_like(design), values, lo, hi).known()[0]
    return z, bool(active_box(z, lo, hi)), singular, True


def flight_rows(ids, held, selections):
    for engine, cycle in ids.iloc[held][["engine", "cycle"]].drop_duplicates().itertuples(index=False):
        pool = np.flatnonzero(ids.cycle.to_numpy()[held]==cycle)
        s4 = np.searchsorted(held, selections[engine, cycle])
        assert len(pool) == 64 and len(s4) == 8 and np.isin(s4, pool).all()
        yield cycle, {8: s4, 64: pool}


def main(h5, out):
    ids, w, measured, target, virtual, _, _, meta = read(h5)
    selections = fixed_choices(ids)
    virtual_states = virtual[["P30", "W25"]].to_numpy(copy=True)
    bank = FoldBank(ids, w, np.delete(measured, NC, axis=1), virtual_states)
    reports, state_outputs, audit, solver_audit = [], [], [], []
    for outer in ENGINES:
        scope = tuple(int(e) for e in ENGINES if e != outer)
        held, fit = bank.rows([outer]), bank.rows(scope)
        assert len(held) == 4160 and len(fit) == 20800
        assert np.intersect1d(fit, held).size == 0
        flights = list(flight_rows(ids, held, selections))
        candidates = []
        for mode in ("J2_noNc", "Oracle_D", *NAMES):
            training_targets = target.copy()
            training_targets[held] = np.nan

            def prepare():
                model, _ = bank.forward(scope, mode, training_targets)
                white, innovation = calibrate(bank, outer, scope, mode, training_targets, model)
                observation, rec = bank.observe(scope, outer, mode)
                return model, white, innovation, observation, rec

            if mode == "Oracle_D":
                model, white, innovation, observation, rec = prepare()
            else:
                with bank.hide_virtual(held):
                    model, white, innovation, observation, rec = prepare()
            standardized_target = model.state_scale.transform(training_targets[fit])
            lo, hi = standardized_target.min(0), standardized_target.max(0)
            enabled = innovation is None or innovation.passed()
            a, x = inverse_arrays(mode, model, observation, w[held], white, innovation, rec)
            for cycle, selections_by_budget in flights:
                for budget, rows in selections_by_budget.items():
                    z, boundary, singular, valid = solve_flight(a[rows], x[rows], lo, hi, enabled)
                    if valid and cycle in (flights[0][0], flights[-1][0]):
                        design, observed = a[rows].reshape(-1, 2), x[rows].ravel()
                        independent = lsq_linear(design, observed, bounds=(lo, hi), tol=1e-12)
                        assert independent.success
                        ours, theirs = np.linalg.norm(design@z-observed)**2, 2*independent.cost
                        gap = abs(ours-theirs)/max(1., theirs)
                        assert gap < 1e-8
                        solver_audit.append(dict(engine=outer, cycle=cycle, budget=budget, model=mode,
                                                 relative_objective_gap=gap))
                    value = model.state_scale.inverse_transform(z[None])[0] if valid else [np.nan, np.nan]
                    candidates.append(dict(engine=outer, cycle=cycle, budget=budget, model=mode,
                                           pred_eff=value[0], pred_flow=value[1], health_boundary=boundary if valid else False,
                                           valid=bool(valid), sigma_max=singular[0], sigma_min=singular[1]))
            audit.append(dict(engine=outer, model=mode, innovation_pass=enabled,
                              conditional_eigen_min=(innovation.eigs[0] if innovation else np.nan),
                              conditional_eigen_max=(innovation.eigs[-1] if innovation else np.nan),
                              max_abs_cross_error_corr=(innovation.maximum_correlation_after if innovation else np.nan)))
            if rec is not None:
                rows = ids.iloc[held].assign(model=mode)
                tmp = rows.assign(pred_P30=rec.absolute[:, 0], pred_W25=rec.absolute[:, 1],
                                  P30=bank.q[held, 0], W25=bank.q[held, 1],
                                  P30_ref=rec.healthy_absolute[:, 0], W25_ref=rec.healthy_absolute[:, 1],
                                  Ps30=bank.x[held, PS], true_eff=target[held,0], true_flow=target[held,1])
                state_outputs.append(tmp)
        # Health ground truth is attached after all held flight estimates.
        by_cycle = ids.iloc[held].assign(true_eff=target[held,0], true_flow=target[held,1])
        assert by_cycle.groupby("cycle")[["true_eff", "true_flow"]].nunique().eq(1).all().all()
        labels = by_cycle[["cycle", "true_eff", "true_flow"]].drop_duplicates()
        frame = pd.DataFrame(candidates).merge(labels, on="cycle", validate="many_to_one")
        reports.append(frame)
        print(f"Engine {outer}: {len(flights)} Flüge, Status " +
              ", ".join(f"{r['model']}={r['innovation_pass']}" for r in audit[-4:]), flush=True)
    pd.DataFrame(bank.audit).to_csv(out/"reconstruction_splits.csv", index=False)
    pd.DataFrame(bank.fit_audit).to_csv(out/"reconstruction_fits.csv", index=False)
    pd.DataFrame(bank.gradient_audit).to_csv(out/"jacobian_checks.csv", index=False)
    pd.DataFrame(audit).to_csv(out/"covariance_checks.csv", index=False)
    pd.DataFrame(bank.calibration_audit).to_csv(out/"covariance_splits.csv", index=False)
    pd.DataFrame(solver_audit).to_csv(out/"solver_checks.csv", index=False)
    pd.concat(reports, ignore_index=True).to_csv(out/"inverse_predictions.csv.gz", index=False, compression=GZIP)
    pd.concat(state_outputs, ignore_index=True).to_csv(out/"state_predictions.csv.gz", index=False, compression=GZIP)
    (out/"dataset.json").write_text(json.dumps(meta, indent=2)+"\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--h5", type=Path, required=True)
    cli.add_argument("--out", type=Path, default=HERE)
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    main(args.h5, args.out)
