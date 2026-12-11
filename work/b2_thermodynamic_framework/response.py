"""Affine conditional state response with fold-local standardization."""
from dataclasses import dataclass

import numpy as np
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

from forward_feasibility import design


@dataclass
class AffineResponse:
    w_scale: StandardScaler
    state_scale: StandardScaler
    output_scale: StandardScaler
    ridge: Ridge
    columns: tuple

    @classmethod
    def train(cls, w, state, outputs):
        sw, sz, sr = (StandardScaler().fit(values) for values in (w, state, outputs))
        columns = tuple(range(state.shape[1]))
        features = design(sw.transform(w), sz.transform(state), columns)
        fit = Ridge(alpha=1.).fit(features, sr.transform(outputs))
        return cls(sw, sz, sr, fit, columns)

    def predict(self, w, state):
        features = design(self.w_scale.transform(w), self.state_scale.transform(state), self.columns)
        return self.output_scale.inverse_transform(self.ridge.predict(features))

    def native_sensitivity(self, w):
        normalized = self.w_scale.transform(w)
        n_states, n_w = len(self.columns), w.shape[1]
        base = 2*n_w + n_w*(n_w-1)//2
        main = self.ridge.coef_[:, base:base + n_states]
        interactions = self.ridge.coef_[:, base + n_states:].reshape(-1, n_w, n_states)
        values = main + np.einsum("nw,swk->nsk", normalized, interactions)
        return values*self.output_scale.scale_[None, :, None]/self.state_scale.scale_[None, None, :]
