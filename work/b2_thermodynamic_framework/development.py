"""Read verified Development slices and compute station-qualified proxies."""
import argparse
from importlib.metadata import version
import json
from pathlib import Path
import sys

import h5py
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

from thermo import ABS_R_TO_K, LBM_TO_KG, PSIA_TO_PA, states, variable_cp

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
for sibling in ("b2_failure_mechanisms", "b2_joint_inverse_pilot", "b2_mathematical_framework"):
    sys.path.insert(0, str(WORK / sibling))
from common import ENGINES, SENSORS, load_pool
from forward_feasibility import design
from run_pilot import archived_choices

VIRTUAL = ("P30", "W25", "T40", "P45", "W31", "W32")
EXTRA_VIRTUAL = ("W22", "W48")
OPERATING = ("alt", "Mach", "TRA", "T2")

# Names/order are independently verified against *_var; descriptions and units are Tables 4–8.
TABLES = {
    "W": {
        "alt": ("ft", "Flughöhe", "flight"),
        "Mach": ("1", "Machzahl", "flight"),
        "TRA": ("%", "Throttle-resolver angle", "flight"),
        "T2": ("°R", "Gesamttemperatur am Fan-Eintritt", "2"),
    },
    "X_s": {
        "T24": ("°R", "Gesamttemperatur am LPC-Austritt", "24"),
        "T30": ("°R", "Gesamttemperatur am HPC-Austritt", "30"),
        "T48": ("°R", "Gesamttemperatur am HPT-Austritt", "48"),
        "T50": ("°R", "Gesamttemperatur am LPT-Austritt", "50"),
        "P15": ("psia", "Gesamtdruck im Bypasskanal", "15"),
        "P2": ("psia", "Gesamtdruck am Fan-Eintritt", "2"),
        "P21": ("psia", "Gesamtdruck am Fan-Austritt", "21"),
        "P24": ("psia", "Gesamtdruck am LPC-Austritt", "24"),
        "Ps30": ("psia", "Statischer Druck am HPC-Austritt", "30"),
        "P40": ("psia", "Gesamtdruck am Brennkammeraustritt", "40"),
        "P50": ("psia", "Gesamtdruck am LPT-Austritt", "50"),
        "Nf": ("rpm", "Physische Fandrehzahl", "fan shaft"),
        "Nc": ("rpm", "Physische Kerndrehzahl", "HP shaft"),
        "Wf": ("lbm/s (pps)", "Brennstoffmassenstrom", "burner"),
    },
    "X_v": {
        "T40": ("°R", "Gesamttemperatur am Brennkammeraustritt", "40"),
        "P30": ("psia", "Gesamtdruck am HPC-Austritt", "30"),
        "P45": ("psia", "Gesamtdruck am HPT-Austritt (Bezeichnung laut Datensatzpublikation)", "45"),
        "W21": ("lbm/s (pps)", "Fan-Massenstrom", "21"),
        "W22": ("lbm/s", "LPC-Austrittsmassenstrom", "22"),
        "W25": ("lbm/s", "HPC-Eintrittsmassenstrom", "25"),
        "W31": ("lbm/s", "HPT-Kühlluftstrom", "31"),
        "W32": ("lbm/s", "HPT-Kühlluftstrom", "32"),
        "W48": ("lbm/s", "HPT-Austrittsmassenstrom", "48"),
        "W50": ("lbm/s", "LPT-Austrittsmassenstrom", "50"),
        "SmFan": ("1 (Tabellenangabe –)", "Stall Margin des Fans", "fan"),
        "SmLPC": ("1 (Tabellenangabe –)", "Stall Margin des LPC", "LPC"),
        "SmHPC": ("1 (Tabellenangabe –)", "Stall Margin des HPC", "HPC"),
        "phi": ("(lbm/s)/psi", "Brennstoffmassenstrom geteilt durch Ps30", "burner/HPC"),
    },
    "T": {f"{part}_{kind}_mod": ("1", f"{part}-{title}modifikator", part)
          for part in ("fan", "LPC", "HPC", "HPT", "LPT")
          for kind, title in (("eff", "Wirkungsgrad"), ("flow", "Durchflusskapazitäts"))},
    "A": {"unit": ("1", "Triebwerks-ID", "none"), "cycle": ("1", "Flugzyklus", "none"),
          "Fc": ("1", "Flugklasse", "none"), "hs": ("1", "Gesundheitszustandslabel", "none")},
}


def take(dataset, rows):
    """Read sparse requested rows in contiguous HDF5 blocks without reading other arrays."""
    rows = np.asarray(rows)
    order = np.argsort(rows)
    blocks = rows[order] // 65536
    return_array = np.empty((len(rows), dataset.shape[1]), dtype=dataset.dtype)
    for indices in np.split(order, np.flatnonzero(np.diff(blocks)) + 1):
        wanted = rows[indices]
        first, last = wanted.min(), wanted.max()
        return_array[indices] = dataset[first:last + 1][wanted - first]
    return return_array


def locked_rows():
    lock = pd.read_csv(HERE / "LOCKED_FLIGHT_DESIGN.csv.gz")
    assert len(lock) == 24960 and lock.h5_row.is_unique
    assert lock.groupby(["engine", "cycle"]).size().eq(64).all()
    return lock


def fixed_choices(ids):
    lock = locked_rows()
    np.testing.assert_array_equal(lock.h5_row, ids.h5_row)
    selected = lock.loc[lock.s4_order >= 0]
    choices = {key: block.sort_values("s4_order").index.to_numpy()
               for key, block in selected.groupby(["engine", "cycle"])}
    assert len(choices) == 390 and all(len(rows) == 8 for rows in choices.values())
    if (WORK / "b2_ds05_multipoint_transfer" / "flight_point_selections.csv").exists():
        for key, rows in archived_choices(ids).items():
            np.testing.assert_array_equal(rows, choices[key])
    return choices


def read(path, require_neighbours=False):
    locked = locked_rows()
    ids = locked[["h5_row", "engine", "cycle"]].copy()
    row = ids.h5_row.to_numpy()
    maps = []
    used_tables = {"W": 4, "X_s": 5, "X_v": 6, "T": 7, "A": 8}
    h5_shapes = {}
    with h5py.File(path, "r") as f:
        names = {group: tuple(x.decode().strip() for x in f[f"{group}_var"][:]) for group in TABLES}
        no_attrs = not any(len(f[key].attrs) for key in
            ["/", *(f"{group}_{kind}" for group in TABLES for kind in ("var", "dev"))])
        for group, definitions in TABLES.items():
            dataset = f[f"{group}_dev"]
            h5_shapes[group] = tuple(dataset.shape)
            assert set(names[group]) == set(definitions) and dataset.shape[1] == len(definitions)
            for column, key in enumerate(names[group]):
                unit, meaning, station = definitions[key]
                disposition = {"W": "operating_input", "X_s": "measured_input",
                               "X_v": "oracle_or_training_supervision_only",
                               "T": "target" if key.startswith("HPC") else "excluded_health",
                               "A": "fold_selection_only" if key in ("unit", "cycle") else "excluded_auxiliary"}
                maps.append(dict(group=group, index_zero_based=column, variable=key, unit=unit,
                                 description=meaning, station=station, role=disposition[group],
                                 publication_table=used_tables[group]))
        assert names["W"] == OPERATING and names["X_s"] == tuple(SENSORS)
        assert names["T"][4:6] == ("HPC_eff_mod", "HPC_flow_mod")
        w = take(f["W_dev"], row)
        raw = take(f["X_s_dev"], row)
        target = take(f["T_dev"], row)[:, 4:6]
        if (WORK / "b2_ds05_multipoint_transfer" / "candidate_arrays.npz").exists():
            expected_ids, expected_w, expected_raw, expected_target = load_pool()
            pd.testing.assert_frame_equal(expected_ids, ids)
            for actual, expected in zip((w, raw, target), (expected_w, expected_raw, expected_target)):
                np.testing.assert_array_equal(actual, expected)
        aux = take(f["A_dev"], row)
        np.testing.assert_array_equal(aux[:, :2], ids[["engine", "cycle"]])
        all_virtual = take(f["X_v_dev"], row)
        virtual = pd.DataFrame(all_virtual, columns=names["X_v"])[list(VIRTUAL + EXTRA_VIRTUAL)]
        difference = distance = None
        if require_neighbours:
            next_row = np.minimum(row + 1, len(f["A_dev"]) - 1)
            next_aux = take(f["A_dev"], next_row)
            same = (next_aux[:, :2] == aux[:, :2]).all(axis=1) & (next_row != row)
            next_nc = take(f["X_s_dev"], next_row)[:, SENSORS.index("Nc")]
            # Native sample interval is not recorded on the Development rows.
            nc = raw[:, SENSORS.index("Nc")]
            difference = np.where(same, next_nc - nc, np.nan)
            distance = np.where(same, nc * difference * (2*np.pi / 60)**2, np.nan)
    meta = dict(development_shapes=h5_shapes, no_units_in_hdf_attributes=no_attrs,
                verified_rows=len(ids), packages={p: version(p) for p in ("h5py", "numpy", "scipy", "scikit-learn")})
    return ids, w, raw, target, virtual, (difference, distance), pd.DataFrame(maps), meta


def intermediate(raw, virtual, transients):
    m = pd.DataFrame(raw, columns=SENSORS)
    t_in, t_out = [m[name].to_numpy() * ABS_R_TO_K for name in ("T24", "T30")]
    p_in, p_out = [values.to_numpy() * PSIA_TO_PA for values in (m.P24, virtual.P30)]
    mass, speed = virtual.W25.to_numpy() * LBM_TO_KG, m.Nc.to_numpy()
    assert np.all((t_in > 0) & (t_out > t_in) & (p_out > p_in) & (p_in > 0) & (mass > 0) & (speed > 0))
    ref = states(t_in, t_out, p_in, p_out, mass, speed)
    table = pd.DataFrame(ref)
    work, efficiency = variable_cp(t_in, t_out, ref["pressure_ratio"])
    limitations = {
        "P25_minus_1pct": states(t_in, t_out, p_in*.99, p_out, mass, speed),
        "P25_minus_3pct": states(t_in, t_out, p_in*.97, p_out, mass, speed),
        "T25_plus_1pct": states(t_in*1.01, t_out, p_in, p_out, mass, speed),
        "T25_minus_1pct": states(t_in*.99, t_out, p_in, p_out, mass, speed),
        "variable_cp_illustrative": dict(work_kJ_kg=work / 1e3, HPC_power_MW=mass*work/1e6, eta_is=efficiency),
        # Mass extracted between zero and full compressor specific work are limiting cases.
        "5pct_bleed_zero_work_bound": dict(HPC_power_MW=ref["HPC_power_MW"]*.95),
    }
    context = pd.DataFrame(dict(
        Ps30_over_P30=m.Ps30/virtual.P30, W22_minus_W25_over_W25=(virtual.W22-virtual.W25)/virtual.W25,
        W31_plus_W32_over_W25=(virtual.W31+virtual.W32)/virtual.W25, W48_over_W25=virtual.W48/virtual.W25,
        dNc_per_sample=transients[0], shaft_acceleration_proxy_per_inertia_times_dt=transients[1]))
    return table, context, limitations


def regress_out_operating(w, outputs, train, held):
    std = StandardScaler().fit(w[train])
    data = design(std.transform(w), np.zeros((len(w), 1)), ())
    model = Ridge(alpha=1.).fit(data[train], outputs[train])
    return outputs[held] - model.predict(data[held])


def flight_correlations(ids, w, results, targets, change):
    units, cycles = ids.engine.to_numpy(), ids.cycle.to_numpy()
    budget8 = fixed_choices(ids)
    records = []
    for outer in ENGINES:
        train, held = np.flatnonzero(units != outer), np.flatnonzero(units == outer)
        corrected = regress_out_operating(w, results.to_numpy(), train, held)
        frame = pd.DataFrame(corrected, columns=results.columns, index=held)
        frame["cycle"] = cycles[held]
        frame["eff"], frame["flow"] = targets[held].T
        threshold = np.nanquantile(np.abs(change[train]), .75)
        for group, row_subset in {"raw_64": held, "W_adjusted_64": held,
                                  "W_adjusted_S4_8": np.concatenate(
                                      [rows for (engine, _), rows in budget8.items() if engine == outer]),
                                  "W_adjusted_quieter": held[np.abs(change[held]) <= threshold],
                                  "W_adjusted_more_transient": held[np.abs(change[held]) > threshold]}.items():
            candidate = frame.loc[row_subset].copy()
            if group == "raw_64":
                candidate[results.columns] = results.loc[row_subset, results.columns]
            by_flight = candidate.groupby("cycle").median()
            for health in ("eff", "flow"):
                for key in results.columns:
                    records.append(dict(engine=int(outer), target=health, proxy=key, group=group,
                                        n_flights=len(by_flight), n_rows=len(candidate),
                                        transient_threshold_rpm_per_sample=threshold,
                                        rho=spearmanr(by_flight[key], by_flight[health]).statistic))
    return pd.DataFrame(records)


def main(source, out):
    ids, w, raw, target, virtual, transient, mapping, meta = read(source, require_neighbours=True)
    state, context, limitations = intermediate(raw, virtual, transient)
    mapping.to_csv(out / "SENSOR_STATE_MAPPING.csv", index=False)
    state.join(context).describe(percentiles=[.05, .5, .95]).T.to_csv(out / "intermediate_summary.csv")
    intervals = []
    for assessment, changed in limitations.items():
        for key, values in changed.items():
            shift = 100 * (values / state[key] - 1)
            intervals.append(dict(assumption=assessment, proxy=key, p05=shift.quantile(.05),
                                  median=shift.median(), p95=shift.quantile(.95)))
    pd.DataFrame(intervals).to_csv(out / "proxy_sensitivity.csv", index=False)
    flight_correlations(ids, w, state, target, transient[0]).to_csv(out / "state_health_correlations.csv", index=False)
    meta.update(eta_is_above_one=int((state.eta_is > 1).sum()),
                rows_with_adjacent_sample=int(np.isfinite(transient[0]).sum()),
                missing_adjacent_sample=int(np.isnan(transient[0]).sum()),
                n_flights=len(ids[["engine", "cycle"]].drop_duplicates()))
    (out / "development_audit.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--h5", type=Path, required=True)
    cli.add_argument("--out", type=Path, default=HERE)
    args = cli.parse_args()
    main(args.h5, args.out)
