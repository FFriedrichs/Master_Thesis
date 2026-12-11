"""Supervised physical-state reconstruction from non-Nc measurements."""
from dataclasses import dataclass
import warnings

import numpy as np
from sklearn.exceptions import ConvergenceWarning
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler

from response import AffineResponse


@dataclass
class NeuralPredictor:
    inputs: StandardScaler
    output: StandardScaler
    regressor: MLPRegressor

    @classmethod
    def train(cls, w, residual, truth, parameters):
        x = np.column_stack((w, residual))
        sw, sy = StandardScaler().fit(x), StandardScaler().fit(truth)
        parameters = {**parameters, "hidden_layer_sizes": tuple(parameters["hidden_layer_sizes"])}
        model = MLPRegressor(**parameters)
        # Reaching the prespecified epoch count is expected. Record actual iterations and loss.
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=ConvergenceWarning,
                                    message="Stochastic Optimizer: Maximum iterations.*")
            model.fit(sw.transform(x), sy.transform(truth))
        assert np.isfinite(model.loss_) and len(model.loss_curve_) == parameters["max_iter"]
        return cls(sw, sy, model)

    def inputs_scaled(self, w, residual):
        return self.inputs.transform(np.column_stack((w, residual)))

    def predict(self, w, residual):
        return self.output.inverse_transform(self.regressor.predict(self.inputs_scaled(w, residual)))

    def sensitivity(self, w, residual):
        x = self.inputs_scaled(w, residual)
        a, b, c = self.regressor.coefs_
        ta, tb, _ = self.regressor.intercepts_
        h1 = np.tanh(x @ a + ta)
        h2 = np.tanh(h1 @ b + tb)
        n_operating = w.shape[1]
        layers = (c.T[None, :, :] * (1-h2*h2)[:, None, :]) @ b.T
        layers = (layers * (1-h1*h1)[:, None, :]) @ a[n_operating:].T
        return layers*self.output.scale_[None, :, None]/self.inputs.scale_[n_operating:][None, None, :]


@dataclass
class StateModel:
    name: str
    predictor: object
    ps30_index: int

    @classmethod
    def train(cls, name, w, residual, ps30, truth, ps_index, parameters):
        physical = np.column_stack((truth[:, 0] - ps30, truth[:, 1]))
        assert np.all(physical > 0) and np.isfinite(physical).all()
        label = np.log(physical)
        predictor = (AffineResponse.train(w, residual, label) if name == "Ridge"
                     else NeuralPredictor.train(w, residual, label, parameters))
        return cls(name, predictor, ps_index)

    def infer(self, w, residual, raw_ps30, ref_ps30):
        h = self.predictor.predict(w, residual)
        base = self.predictor.predict(w, np.zeros_like(residual))
        raw, healthy = np.exp(h), np.exp(base)
        raw[:, 0] += raw_ps30
        healthy[:, 0] += ref_ps30
        assert np.isfinite(raw).all() and np.isfinite(healthy).all()
        assert (raw[:, 0] > raw_ps30).all() and (raw[:, 1] > 0).all()
        gradient = (self.predictor.native_sensitivity(w) if self.name == "Ridge"
                    else self.predictor.sensitivity(w, residual))
        gradient *= np.exp(h)[:, :, None]
        gradient[:, 0, self.ps30_index] += 1
        return raw, raw-healthy, gradient
