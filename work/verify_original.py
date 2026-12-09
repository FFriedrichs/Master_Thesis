from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

root = Path('/workspace/work')
with h5py.File(root / 'N-CMAPSS_DS05.h5', 'r') as h5:
    a = h5['A_dev'][::100, :2]
    w = h5['W_dev'][::100, :]
    x = h5['X_s_dev'][::100, :2]
tau = x[:, 1] / x[:, 0]
scale = w.std(axis=0)
scale[scale == 0] = 1
for engine, count, median in ((1, 1074, .01634), (5, 703, .01313)):
    mask = a[:, 0] == engine
    first, last = a[mask, 1].min(), a[mask, 1].max()
    span = last - first
    early = np.flatnonzero(mask & (a[:, 1] <= first + .15 * span))
    late = np.flatnonzero(mask & (a[:, 1] >= last - .15 * span))
    distances, neighbors = cKDTree(w[late] / scale).query(w[early] / scale)
    keep = distances < .35
    early_idx, late_idx = early[keep], late[neighbors[keep]]
    pairs = pd.read_csv(root / 'actual' / f'engine_{engine}' / 'pairs.csv')
    assert len(pairs) == count
    np.testing.assert_array_equal(pairs.early_h5_row, early_idx * 100)
    np.testing.assert_array_equal(pairs.late_h5_row, late_idx * 100)
    np.testing.assert_allclose(pairs.matching_distance, distances[keep], atol=1e-14)
    np.testing.assert_allclose(pairs.delta_tau, tau[late_idx] - tau[early_idx], atol=1e-14)
    assert round(pairs.delta_tau.median(), 5) == median
    print(f'Engine {engine}: all raw indices, distances, temperature ratio deltas and notebook median verified')
