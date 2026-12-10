"""Small affine-in-health neural forward model with deterministic NumPy training."""
from dataclasses import dataclass

import numpy as np
from sklearn.preprocessing import StandardScaler


def forward(weights, w, theta):
    w1, b1, w2, b2, wa, ba, wb, bb = weights
    h1 = np.tanh(w @ w1 + b1)
    h2 = np.tanh(h1 @ w2 + b2)
    a = h2 @ wa + ba
    b = (h2 @ wb + bb).reshape(-1, 14, 2)
    return a + np.einsum("nsk,nk->ns", b, theta), (h1, h2, a, b)


def loss_gradient(weights, w, theta, actual, l2):
    pred, (h1, h2, _, _) = forward(weights, w, theta)
    error = pred - actual
    da = error * (2/error.size)
    db = (da[:, :, None] * theta[:, None, :]).reshape(len(theta), 28)
    d2 = (da @ weights[4].T + db @ weights[6].T) * (1 - h2**2)
    d1 = (d2 @ weights[2].T) * (1 - h1**2)
    terms = [(w, d1), (h1, d2), (h2, da), (h2, db)]
    grad = []
    cost = np.mean(error**2)
    for kernel, (inputs, delta) in zip(weights[::2], terms):
        cost += l2/2 * np.sum(kernel**2)
        grad.extend((inputs.T @ delta + l2*kernel, delta.sum(axis=0)))
    return cost, grad


@dataclass
class Structured:
    weights: list
    w_scale: StandardScaler
    y_scale: StandardScaler
    r_scale: StandardScaler

    def predict(self, w, theta):
        values, _ = forward(self.weights, self.w_scale.transform(w), self.y_scale.transform(theta))
        return self.r_scale.inverse_transform(values)

    def native_sensitivity(self, w):
        scaled = self.w_scale.transform(w)
        _, (_, _, _, b) = forward(self.weights, scaled, np.zeros((len(w), 2)))
        return b * self.r_scale.scale_[None, :, None] / self.y_scale.scale_[None, None, :]

    def checkpoint(self):
        return {f"p{i}": value for i, value in enumerate(self.weights)}


def fit(w, theta, residual, config):
    sw, sy, sr = [StandardScaler().fit(a) for a in (w, theta, residual)]
    x, y, z = [scale.transform(a) for a, scale in ((w, sw), (theta, sy), (residual, sr))]
    rng = np.random.default_rng(config["initialization_seed"])
    weights = []
    for fan_in, fan_out in ((4,16), (16,16), (16,14), (16,28)):
        radius = np.sqrt(6/(fan_in + fan_out))
        weights.extend((rng.uniform(-radius, radius, (fan_in,fan_out)), np.zeros(fan_out)))
    momentum = [np.zeros_like(p) for p in weights]
    second = [np.zeros_like(p) for p in weights]
    # The locked training pool contains exactly 64 equally weighted rows per flight.
    flights = np.arange(len(w)).reshape(-1, 64)
    size = config["flights_per_batch"]
    loss_trace = []
    step = 0
    for epoch in range(config["epochs"]):
        order = rng.permutation(len(flights))
        for start in range(0, len(order), size):
            idx = flights[order[start:start+size]].ravel()
            loss, gradient = loss_gradient(weights, x[idx], y[idx], z[idx], config["l2"])
            if not np.isfinite(loss) or not all(np.isfinite(g).all() for g in gradient):
                raise FloatingPointError(f"Nonfinite neural training at epoch {epoch}, step {step}.")
            step += 1
            for p, m, v, g in zip(weights, momentum, second, gradient):
                m[:] = .9*m + .1*g
                v[:] = .999*v + .001*g**2
                p -= config["learning_rate"] * (m / (1 - .9**step)) / (np.sqrt(v / (1 - .999**step)) + 1e-8)
        if epoch in {0, 9, 29, config["epochs"]-1}:
            cost = loss_gradient(weights, x, y, z, config["l2"])[0]
            loss_trace.append((epoch+1, float(cost)))
    return Structured(weights, sw, sy, sr), loss_trace


def check_gradient(model):
    rng = np.random.default_rng(5201)
    x, theta, actual = rng.normal(size=(9,4)), rng.normal(size=(9,2)), rng.normal(size=(9,14))
    direction = [rng.normal(size=a.shape) for a in model.weights]
    base = model.weights
    step = 1e-5
    k = 1e-4
    a = [p + step*d for p,d in zip(base,direction)]
    b = [p - step*d for p,d in zip(base,direction)]
    check = (loss_gradient(a,x,theta,actual,k)[0]-loss_gradient(b,x,theta,actual,k)[0])/(2*step)
    analytic = sum(np.sum(g*d) for g,d in zip(loss_gradient(base,x,theta,actual,k)[1],direction))
    return abs(check-analytic)/max(1.,abs(analytic))
