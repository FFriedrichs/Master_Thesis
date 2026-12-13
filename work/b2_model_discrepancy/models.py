"""Fold-local response fits, archived OOF errors and regularized working covariances."""
from dataclasses import dataclass
from pathlib import Path
import json
import sys

import numpy as np
from sklearn.linear_model import Ridge
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
sys.path.insert(0, str(WORK / 'b2_bias_robust_selection'))
from fold_data import (ENGINES, FLIGHT, FULL, NC, SENSORS, WITHOUT, crossfit_reference,
                       fixed_choices, healthy, load_development, train_models)
from inverse import covariance
from phase51_inputs import SCENARIOS, offset_truth
from profile_inverse import Profile

CFG = json.loads((HERE / 'protocol.json').read_text())
CC, MC = CFG['conditional'], CFG['mean']
GROUPS = CC['physical_groups']
GROUP_INDEX = np.array([next(i for i, g in enumerate(GROUPS.values()) if s in g) for s in SENSORS])
MASK = GROUP_INDEX[:, None] == GROUP_INDEX[None, :]
ARCHIVE = WORK / 'b2_joint_inverse_pilot' / 'inner'
PHASE51 = WORK / 'b2_mathematical_framework'
OFFSET_SCALE = .001


@dataclass
class ResponseFit:
    train: np.ndarray
    held: np.ndarray
    model: object
    reference: np.ndarray
    residual: np.ndarray
    error: np.ndarray
    healthy_ratio: np.ndarray
    healthy_outside: np.ndarray


class Development:
    def __init__(self, path, archive):
        self.ids, self.w, self.raw, self.y = load_development(path)
        self.units = self.ids.engine.to_numpy()
        self.cycles = self.ids.cycle.to_numpy()
        self.s4 = fixed_choices(self.ids)
        self.all64 = self.ids.groupby(FLIGHT).indices
        self.archive = archive
        self.fits = {}
        self.audit = []

    def fit(self, excluded):
        excluded = tuple(sorted(excluded))
        if excluded in self.fits:
            return self.fits[excluded]
        hold = np.isin(self.units, excluded)
        train, held = np.flatnonzero(~hold), np.flatnonzero(hold)
        training_resid, measured_resid = crossfit_reference(
            self.w, self.raw, self.units, self.cycles, train, held)
        model = train_models(self.w[train], self.y[train], training_resid)['joint']
        early = train[self.cycles[train] <= healthy.EARLY_MAX_CYCLE]
        scaler, knn = healthy.fit_reference(self.w, self.raw, early)
        reference = knn.predict(scaler.transform(self.w[held]))
        np.testing.assert_allclose(reference + measured_resid, self.raw[held], rtol=0, atol=1e-10)
        distance, threshold, outside = healthy.coverage(self.w, self.units, early, held, scaler, knn)
        # Truth on a held engine enters forward-error scoring, never the inverse inputs.
        error = measured_resid - model.predict(self.w[held], self.y[held])
        path = self.archive / ('pair_' + '_'.join(map(str, excluded)) + '.npz')
        gap = None
        if len(excluded) == 2 and path.exists():
            with np.load(path, allow_pickle=False) as historical:
                np.testing.assert_array_equal(historical['train'], train)
                np.testing.assert_array_equal(historical['held'], held)
                archived_error = -historical['forward_error']
            gap = float(np.max(np.abs(archived_error - error)))
            np.testing.assert_allclose(archived_error, error, rtol=1e-9, atol=1e-8)
            error = archived_error
        self.audit.append(dict(excluded='|'.join(map(str, excluded)), n_train=len(train),
                               n_held=len(held), max_archive_error_gap=gap))
        result = ResponseFit(train, held, model, reference, measured_resid, error,
                             distance / threshold, outside.any(axis=1))
        self.fits[excluded] = result
        return result

    def oof(self, excluded):
        """For each remaining engine use a fit excluding it and the listed holdouts."""
        pieces = []
        for engine in ENGINES[~np.isin(ENGINES, excluded)]:
            child = self.fit((*excluded, engine))
            own = self.units[child.held] == engine
            pieces.append((child.held[own], child.error[own]))
        rows = np.concatenate([r for r, _ in pieces])
        assert np.array_equal(rows, np.flatnonzero(~np.isin(self.units, excluded)))
        return rows, np.concatenate([v for _, v in pieces])


def shrink_cov(errors):
    sample = np.cov(errors, rowvar=False, ddof=1)
    weight = CC['diagonal_shrinkage']
    return (1 - weight) * sample + weight * np.diag(np.diag(sample))


def eigen_floor(cov, anchor):
    """Apply the floor in units of historical marginal error standard deviations."""
    scale = np.sqrt(np.diag(anchor))
    units = scale[:, None] * scale
    spectrum, directions = np.linalg.eigh(cov / units)
    fixed = np.maximum(spectrum, CC['relative_eigen_floor'])
    return units * ((directions * fixed) @ directions.T), int(np.sum(fixed != spectrum))


class Conditional:
    def __init__(self, w, error, units, sensor_scale):
        self.scale = sensor_scale
        self.error_center = error.mean(axis=0)
        self.constant = covariance(error, sensor_scale)['shrink'] * np.outer(sensor_scale, sensor_scale)
        self.w_scaler = StandardScaler().fit(w)
        ws = self.w_scaler.transform(w)
        self.floor, self.ceiling = ws.min(axis=0), ws.max(axis=0)
        k = CC['support_neighbor_count']
        self.nearest = NearestNeighbors(n_neighbors=k, algorithm='kd_tree').fit(ws)
        distances = []
        for engine in np.unique(units):
            hold = units == engine
            others = NearestNeighbors(n_neighbors=k, algorithm='kd_tree').fit(ws[~hold])
            distances.extend(others.kneighbors(ws[hold], return_distance=True)[0][:, -1])
        self.threshold = np.quantile(distances, CC['support_quantile'])
        self.cuts = np.quantile(w[:, 2], [1 / 3, 2 / 3])
        self.covs = {'A': np.repeat(self.constant[None], 4, axis=0), 'B': [], 'C': []}
        self.regimes = []
        for regime in range(3):
            use = self.bins(w) == regime
            row_count, engine_count = int(use.sum()), len(np.unique(units[use]))
            eligible = row_count >= CC['minimum_local_rows'] and engine_count >= CC['minimum_local_engines']
            entry = dict(regime=regime, n_rows=row_count, n_engines=engine_count, local_allowed=eligible)
            if eligible:
                local = shrink_cov(error[use])
                for name, increment in (('B', local), ('C', local * MASK)):
                    strength = CC['local_covariance_weight']
                    value, floors = eigen_floor((1 - strength) * self.constant + strength * increment,
                                                self.constant)
                    self.covs[name].append(value)
                    entry[f'floored_{name}'] = floors
            else:
                for name in ('B', 'C'):
                    self.covs[name].append(self.constant)
                    entry[f'floored_{name}'] = 0
            self.regimes.append(entry)
        for name in ('B', 'C'):
            self.covs[name] = np.stack([*self.covs[name], self.constant])
        self.mean = Ridge(alpha=MC['ridge_alpha_per_row'] * len(ws)).fit(ws, error / sensor_scale)

    def bins(self, w):
        return np.searchsorted(self.cuts, w[:, 2], side='right')

    def regime(self, w):
        ws = self.w_scaler.transform(w)
        distance = self.nearest.kneighbors(ws, return_distance=True)[0][:, -1]
        outside = ((ws < self.floor - 1e-12) | (ws > self.ceiling + 1e-12)).any(axis=1)
        supported = (~outside) & (distance <= self.threshold)
        return np.where(supported, self.bins(w), 3), distance / self.threshold

    def mean_delta(self, w, regime):
        value = self.mean.predict(self.w_scaler.transform(w)) * self.scale * MC['shrink_factor']
        return np.where(regime[:, None] < 3, value, 0.)

    def whiteners(self, model, channels):
        selected_cov = self.covs[model][:, channels][:, :, channels]
        chol = np.linalg.cholesky(selected_cov)
        return np.linalg.solve(chol, np.broadcast_to(np.eye(len(channels)), chol.shape))


def temporal_rho(blocks):
    """Estimate a shrunk exchangeable correlation for an auxiliary weighting check."""
    numerator, denominator = 0., 0.
    for errors in blocks:
        n = len(errors)
        energy = np.sum(errors ** 2)
        numerator += (np.sum(errors.sum(axis=0) ** 2) - energy) / (n - 1)
        denominator += energy
    raw = numerator / denominator
    fitted = np.clip(raw * CC['time_rho_shrink'], 0., CC['time_rho_max'])
    return float(raw), float(fitted)


def forest_archive(data, fit, engine, archive):
    """Reuse the historical predictions or rebuild unchanged forests for a clean checkout."""
    path = archive / f'fold_{engine}.npz'
    gains = offset_truth(data.ids.iloc[fit.held])
    obs = np.broadcast_to(fit.residual, (len(SCENARIOS), *fit.residual.shape)).copy()
    obs[:, :, NC] += gains * data.raw[fit.held, NC]
    if path.exists():
        with np.load(path, allow_pickle=False) as saved:
            np.testing.assert_array_equal(saved['held'], fit.held)
            np.testing.assert_allclose(saved['observed_residual'], obs, atol=1e-9, rtol=0)
            np.testing.assert_array_equal(saved['true_offset'], gains)
            return obs, gains, saved['baseline'], saved['baseline_without_nc']
    from sklearn.compose import TransformedTargetRegressor
    from sklearn.ensemble import RandomForestRegressor
    settings = json.loads((WORK / 'b2_ds05_multipoint_transfer' / 'training_config.json').read_text())
    params = settings['archived_settings']['model_params']
    tr, _ = crossfit_reference(data.w, data.raw, data.units, data.cycles, fit.train, fit.held)
    forecasts = []
    for channels, trials in ((FULL, obs), (WITHOUT, obs[:1])):
        model = TransformedTargetRegressor(regressor=RandomForestRegressor(**params), transformer=StandardScaler())
        model.fit(np.column_stack((data.w[fit.train], tr[:, channels])), data.y[fit.train])
        forecasts.append(np.stack([model.predict(np.column_stack((data.w[fit.held], x[:, channels]))) for x in trials]))
    return obs, gains, forecasts[0], forecasts[1][0]


def native_design(fit, w):
    center, sd = fit.model.y_scale.mean_, fit.model.y_scale.scale_
    base = fit.model.predict(w, np.broadcast_to(center, (len(w), 2)))
    slopes = fit.model.native_sensitivity(w) * sd
    return base, slopes


def working_arrays(slopes, baseline_nc, white, channels):
    a = white @ slopes[:, channels, :]
    ix = np.flatnonzero(channels == NC)
    unit = white[:, :, ix[0]] * OFFSET_SCALE if len(ix) else np.zeros(a.shape[:2])
    g = baseline_nc[:, None] * unit
    d = unit[..., None] * slopes[:, NC, None, :]
    return a, g, d
