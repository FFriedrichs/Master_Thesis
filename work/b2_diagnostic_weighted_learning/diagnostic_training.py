"""Cross-fitted diagnostic operators and the Phase 5.2 NumPy network."""
from dataclasses import dataclass
import json
from pathlib import Path
import sys

import numpy as np
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
for directory in ('b2_structured_forward_pilot', 'b2_calibration_aware_diagnosis'):
    sys.path.insert(0, str(WORK / directory))
from structured_model import Structured, forward
from calibration import OFFSET_SCALE
from models import (FULL, NC, covariance, native_design, working_arrays)

PROTOCOL = json.loads((HERE / 'protocol.json').read_text())
NETWORK = PROTOCOL['architecture']
CAL = PROTOCOL['scenarios']
DAMPING = PROTOCOL['damping']
TAU = CAL['cal_sd_pct'] / 100 / OFFSET_SCALE
BUDGETS = (8, 64)
MAX_SPECTRAL_WEIGHT = 1 / (2 * DAMPING['min_s0'])


def a_whitener(errors, model):
    scale = model.r_scale.scale_
    normalized = covariance(errors, scale)['shrink']
    return np.linalg.solve(np.linalg.cholesky(normalized), np.diag(1 / scale))


def fitted_operator(a, v):
    p = TAU ** -2
    cross = a.transpose(0, 2, 1) @ v[:, :, None]
    denom = np.sum(v * v, axis=1) + p
    effective = a.transpose(0, 2, 1) @ a - (cross @ cross.transpose(0, 2, 1)) / denom[:, None, None]
    eig = np.linalg.eigvalsh(effective)
    assert np.all(eig[:, 0] > 0)
    singular = np.sqrt(eig)
    damping = np.maximum(DAMPING['min_s0'], DAMPING['relative_to_largest_singular_value'] * singular[:, 1])
    rhs = a.transpose(0, 2, 1) - cross * (v / denom[:, None])[:, None, :]
    operator = np.linalg.solve(effective + damping[:, None, None] ** 2 * np.eye(2), rhs)
    norm = np.sqrt(np.linalg.eigvalsh(operator @ operator.transpose(0, 2, 1))[:, 1])
    assert np.all(norm <= 1 / (2 * damping) + 1e-10)
    return operator, singular, damping, norm


def verify_operator(a, v, k, damping):
    aug_a = np.vstack((a, np.zeros((1, 2))))
    aug_v = np.r_[v, 1 / TAU]
    projected = aug_a - np.outer(aug_v, aug_v @ aug_a / (aug_v @ aug_v))
    left, s, right = np.linalg.svd(projected, full_matrices=False)
    reference = (right.T * (s / (s ** 2 + damping ** 2))) @ left.T
    gap = np.max(np.abs(k - reference[:, :-1]))
    assert gap < 1e-9
    m = len(v)
    matrix = np.eye(m) / m + .05 * k.T @ k
    # Rank-two PSD update to I/m. Check explicit eigenvalues on small fixed blocks.
    assert np.linalg.eigvalsh(matrix[:32, :32]).min() >= (1 / m) - 1e-12
    return float(gap)


@dataclass
class TrainingData:
    w: np.ndarray
    theta: np.ndarray
    output: np.ndarray
    w_scale: StandardScaler
    y_scale: StandardScaler
    r_scale: StandardScaler
    whiten: np.ndarray
    s4: np.ndarray
    k8: np.ndarray
    k64: np.ndarray
    inner: np.ndarray


def training_design(data, e, fit):
    train = fit.train
    w, y = data.w[train], data.y[train]
    n_rows = len(train)
    n_flights = n_rows // 64
    flights = train.reshape(n_flights, 64)
    keys = [(int(data.units[ix[0]]), int(data.cycles[ix[0]])) for ix in flights]
    assert all(np.array_equal(rows, data.all64[k]) for k, rows in zip(keys, flights))
    s4 = np.stack([np.searchsorted(rows, data.s4[key]) for key, rows in zip(keys, flights)])
    assert np.all(flights[np.arange(n_flights)[:, None], s4] == np.stack([data.s4[key] for key in keys]))
    sw, sy, sr = fit.model.w_scale, fit.model.y_scale, fit.model.r_scale
    output = np.empty((n_flights, 64, 14), dtype=np.float64)
    whiten = np.empty((n_flights, 14, 14), dtype=np.float64)
    operators = [np.empty((n_flights, 2, 14*b)) for b in BUDGETS]
    inner = np.array([key[0] for key in keys])
    details = []
    for j in np.unique(inner):
        sub = inner == j
        child = data.fit((e, j))
        covariance_rows, errors = data.oof((e, j))
        assert np.array_equal(covariance_rows, child.train)
        assert not np.isin(data.units[child.train], (e, j)).any()
        assert len(child.train) == 16640 and sub.sum() == 65
        observed = flights[sub].ravel()
        i = np.searchsorted(child.held, observed)
        np.testing.assert_array_equal(child.held[i], observed)
        relative = child.residual[i]
        output[sub] = sr.transform(relative).reshape(-1, 64, 14)
        # Standardized network output error -> native sensor error -> whitened error.
        white = a_whitener(errors, child.model)
        whiten[sub] = white * sr.scale_[None, :]
        native_w = data.w[observed]
        base, slopes = native_design(child, native_w)
        a, v, _ = working_arrays(slopes, child.reference[i, NC] + base[:, NC],
                                 np.broadcast_to(white, (len(i), 14, 14)), FULL)
        a, v = a.reshape(-1, 64, 14, 2), v.reshape(-1, 64, 14)
        ref_error = (child.error[i] @ white.T).reshape(-1, 64, 14)
        idx = np.arange(sub.sum())[:, None]
        for budget, result in zip(BUDGETS, operators):
            rows = s4[sub] if budget == 8 else np.broadcast_to(np.arange(64), (sub.sum(), 64))
            aa, vv = a[idx, rows].reshape(-1, budget*14, 2), v[idx, rows].reshape(-1, budget*14)
            k, sing, damping, norm = fitted_operator(aa, vv)
            result[sub] = k
            error = ref_error[idx, rows].reshape(-1, budget*14)
            gain = np.einsum('fij,fj->fi', k, error)
            gap = verify_operator(aa[0], vv[0], k[0], damping[0])
            details.append(dict(outer_engine=int(e), operator_held_engine=int(j), budget=budget,
                n_flights=int(sub.sum()), train_engines='|'.join(map(str, np.unique(data.units[child.train]))),
                n_covariance_rows=len(covariance_rows), min_s_weak=float(sing[:, 0].min()),
                max_operator_norm=float(norm.max()), min_damping=float(damping.min()),
                max_weight_eigenvalue=float((1/(14*budget) + .05*norm**2).max()),
                min_weight_eigenvalue=1/(14*budget), max_svd_replay_diff=gap,
                oof_sensor_mse=float(np.mean(error**2)), oof_weighted_diag_loss=float(.05*np.mean((gain**2).sum(axis=1)))))
    for fixed in (whiten, s4, *operators):
        fixed.flags.writeable = False
    return TrainingData(sw.transform(w).reshape(-1,64,4), sy.transform(y).reshape(-1,64,2), output,
                        sw, sy, sr, whiten, s4, *operators, inner), details


def init(rng):
    weights = []
    for ins, outs in ((4,16), (16,16), (16,14), (16,28)):
        radius = np.sqrt(6/(ins + outs))
        weights.extend((rng.uniform(-radius, radius, (ins,outs)), np.zeros(outs, dtype=np.float64)))
    return weights


def loss_gradient(weights, group, indices, lam):
    w = group.w[indices].reshape(-1,4)
    q = group.theta[indices].reshape(-1,2)
    prediction, (h1, h2, _, _) = forward(weights, w, q)
    n = len(indices)
    delta = prediction.reshape(n,64,14) - group.output[indices]
    matrix = group.whiten[indices]
    residual = np.einsum('fij,ftj->fti', matrix, delta)
    chosen = group.s4[indices]
    row = np.arange(n)[:,None]
    dres = np.zeros_like(residual)
    sensor, diagnosis = 0., 0.
    for budget, selection, operator in ((8, chosen, group.k8), (64, slice(None), group.k64)):
        r = (residual[row, selection] if budget == 8 else residual).reshape(n, -1)
        k = operator[indices]
        diag = np.einsum('fij,fj->fi', k, r)
        factor = PROTOCOL['train_budget_weights'][str(budget)]
        sensor += factor*np.mean(r**2)
        diagnosis += factor*.5*np.mean(np.sum(diag**2, axis=1))
        grad = factor*(2*r/(n*r.shape[1]) + lam*np.einsum('fij,fi->fj', k, diag)/n)
        if budget == 8:
            dres[row, selection] += grad.reshape(n,budget,14)
        else:
            dres += grad.reshape(n,budget,14)
    da = np.einsum('fij,fti->ftj', matrix, dres).reshape(-1,14)
    db = (da[:,:,None]*q[:,None,:]).reshape(-1,28)
    dh2 = (da @ weights[4].T + db @ weights[6].T)*(1-h2**2)
    dh1 = (dh2 @ weights[2].T)*(1-h1**2)
    l2 = NETWORK['l2']
    reg = l2/2 * sum(np.sum(wi**2) for wi in weights[::2])
    gradient = []
    for kernel, (inp, der) in zip(weights[::2], ((w,dh1), (h1,dh2), (h2,da), (h2,db))):
        gradient.extend((inp.T @ der + l2*kernel, der.sum(axis=0)))
    return (sensor+lam*diagnosis+reg, sensor, diagnosis, reg), gradient


def norm(weights):
    return float(np.sqrt(sum(np.sum(x*x) for x in weights)))


def preflight(design, outer):
    rng = np.random.default_rng(NETWORK['seed'])
    weights = init(rng)
    checks = []
    for engine in np.unique(design.inner):
        indices = np.flatnonzero(design.inner == engine)
        losses, gradients = zip(*(loss_gradient(weights, design, indices, lam) for lam in PROTOCOL['lambda']))
        adjustment = norm([b - a for a,b in zip(*gradients)])
        direction = [rng.normal(size=a.shape) for a in weights]
        step = 1e-5/norm(direction)
        subset = indices[::13]
        gaps = []
        for lam in PROTOCOL['lambda']:
            plus = [w+step*d for w,d in zip(weights,direction)]
            minus = [w-step*d for w,d in zip(weights,direction)]
            diff = (loss_gradient(plus,design,subset,lam)[0][0] -
                    loss_gradient(minus,design,subset,lam)[0][0])/(2*step)
            analytic = sum(np.sum(g*d) for g,d in zip(loss_gradient(weights,design,subset,lam)[1],direction))
            gaps.append(abs(diff-analytic)/max(1.,abs(analytic)))
        assert max(gaps) <= PROTOCOL['numerical']['gradient_rtol']
        assert np.isfinite(losses).all() and np.isfinite([*map(norm,gradients),adjustment]).all()
        checks.append(dict(outer_engine=int(outer), inner_engine=int(engine), n_flights=len(indices),
            initial_sensor=float(losses[0][1]), initial_weighted_diagnosis=float(.1*losses[1][2]),
            diagnostic_to_sensor=float(.1*losses[1][2]/losses[0][1]),
            base_gradient_norm=norm(gradients[0]), weighted_gradient_norm=norm(gradients[1]),
            diagnostic_gradient_norm=adjustment, diagnostic_gradient_ratio=adjustment/norm(gradients[0]),
            directional_derivative_check=max(gaps)))
    return checks


def train(design, lam):
    rng = np.random.default_rng(NETWORK['seed'])
    p = init(rng)
    momentum, second = [np.zeros_like(x) for x in p], [np.zeros_like(x) for x in p]
    history, step = [], 0
    n = len(design.w)
    for epoch in range(1, NETWORK['epochs']+1):
        order = rng.permutation(n)
        for start in range(0,n,NETWORK['batch_flights']):
            indices = order[start:start+NETWORK['batch_flights']]
            loss, gradients = loss_gradient(p, design, indices, lam)
            assert np.isfinite(loss).all() and all(np.isfinite(g).all() for g in gradients)
            step += 1
            for weight, m, v, g in zip(p,momentum,second,gradients):
                m[:] = .9*m + .1*g
                v[:] = .999*v + .001*g*g
                weight -= NETWORK['learning_rate']*(m/(1-.9**step))/(np.sqrt(v/(1-.999**step))+1e-8)
        if epoch in (1,10,30,NETWORK['epochs']):
            (cost, sensor, diag, reg), gradients = loss_gradient(p, design, np.arange(n), lam)
            history.append(dict(epoch=epoch, updates=step, total_loss=cost, sensor_loss=sensor,
                                unweighted_diagnostic_loss=diag, weighted_diagnostic_loss=lam*diag,
                                l2_loss=reg, gradient_norm=norm(gradients)))
    return Structured(p,design.w_scale,design.y_scale,design.r_scale), history
