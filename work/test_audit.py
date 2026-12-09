from pathlib import Path
import os
import subprocess
import sys

import h5py
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

base = Path('/workspace/work')
h5_path = base / 'synthetic.h5'
audit = base / 'audit_ds05.py'
output = base / 'test_run'
unit_and_cycle = [[1, 1], [1, 1], [1, 100], [1, 100], [1, 1],
                  [5, 1], [5, 100], [5, 100], [5, 1], [5, 1]]
alt = [0.01, .03, 0, 4, 2, 100.01, 100, 104, 100.04, 54]
sample_a = np.array([item + [1, 1] for item in unit_and_cycle])
sample_w = np.column_stack([alt, np.full((10, 3), [0.5, 75, 520])])
sample_x = np.c_[[500] * 9 + [0], [1500, 1510, 1550, 1450, 1530,
                                     1520, 1500, 1450, 1540, 1530]]
with h5py.File(h5_path, 'w') as f:
    for block, names, values in [
        ('A', ['unit', 'cycle', 'Fc', 'hs'], sample_a),
        ('W', ['alt', 'Mach', 'TRA', 'T2'], sample_w),
        ('X_s', ['T24', 'T30'], sample_x),
    ]:
        f[f'{block}_var'] = np.array(names, dtype='S5')
        f[f'{block}_dev'] = np.repeat(values.astype(float), 100, axis=0)

subprocess.run([sys.executable, str(audit), '--h5', str(h5_path), '--out', str(output)], check=True)

for engine, expected_median, expected_alt, negative, positive in [
    (1, .08, -.03, 0, 3), (5, -.06, -.025, 2, 0),
]:
    p = output / f'engine_{engine}'
    pair = pd.read_csv(p / 'pairs.csv')
    summary = pd.read_csv(p / 'matching_summary.csv').iloc[0]
    ratio = pd.read_csv(p / 'temperature_ratio.csv').iloc[0]
    balance = pd.read_csv(p / 'balance.csv').set_index('variable')

    w = sample_w / np.where(sample_w.std(axis=0) == 0, 1, sample_w.std(axis=0))
    expected_early = np.flatnonzero((sample_a[:, 0] == engine) & (sample_a[:, 1] == 1))
    expected_late = np.flatnonzero((sample_a[:, 0] == engine) & (sample_a[:, 1] == 100))
    distances, idx = cKDTree(w[expected_late]).query(w[expected_early])
    np.testing.assert_array_equal(pair.early_h5_row, expected_early[distances < .35] * 100)
    np.testing.assert_array_equal(pair.late_h5_row, expected_late[idx[distances < .35]] * 100)
    assert summary.late_partners_used_multiple_times == 1
    assert summary.uses_beyond_first == 2 - (engine == 5)
    assert summary.rejected_early == (engine == 5)
    assert ratio.negative == negative and ratio.positive == positive
    np.testing.assert_allclose(ratio['median'], expected_median)
    np.testing.assert_allclose(balance.loc['alt', 'median'], expected_alt)
    assert pd.read_csv(p / 'reused_late_rows.csv').shape[0] == 1
assert (output / 'delta_temperature_ratio.png').stat().st_size > 2000
assert (output / 'settings.json').is_file()
print('Synthetic audit passed')
