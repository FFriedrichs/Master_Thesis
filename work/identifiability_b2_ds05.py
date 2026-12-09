"""Empirical target support and joint versus separate forests on DS05 Development."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd
from scipy import __version__ as scipy_version
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.spatial.distance import cdist

import healthy_b2_ds05 as pilot
from robust_healthy_b2_ds05 import fixed_sample, write_csv

b2 = pilot.b2
KEYS = ["h5_row", "engine", "cycle"]
FLIGHT = ["engine", "cycle"]
TARGETS = b2.TARGETS
SHORT = dict(zip(TARGETS, ("eff", "flow")))
ARCHIVE = {"A": pilot.VARIANTS[0], "R": pilot.VARIANTS[2]}
ANCHOR_ATOL = .001
CONTRAST_GAP = .005
CALIPER = .35
MIN_W_PAIRS = 8
LIFE_FRACTION_CALIPER = .10
MIN_CELL_ENGINES = 2
MIN_CELL_FLIGHTS = 5
STRONG_FLOW = -.04
BINS = {"eff": [-np.inf, -.02, -.01, np.inf], "flow": [-np.inf, -.04, -.02, -.01, np.inf]}
BAND_LABELS = {"eff": ["≤ −0,02", "bis −0,01", "> −0,01"],
               "flow": ["≤ −0,04", "bis −0,02", "bis −0,01", "> −0,01"]}
METRICS = ("MAE", "RMSE", "Bias")


def read_csv(path):
    return pd.read_csv(path, float_precision="round_trip")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def audit_inputs(root, out):
    baseline, healthy, robustness = (root / name for name in
                                     ("b2_results", "b2_healthy", "b2_healthy_robustness"))
    h5 = root / "N-CMAPSS_DS05.h5"
    old_cfg = read_json(baseline / "config.json")
    pilot_cfg = read_json(healthy / "experiment_config.json")
    robust_cfg = read_json(robustness / "config.json")
    if pilot_cfg["baseline"] != old_cfg or robust_cfg["baseline"] != {
        key: val for key, val in old_cfg.items() if key != "dataset"
    } or (pilot_cfg["reference_cycle_max"], pilot_cfg["reference_k"]) != (10, 15):
        raise ValueError("Historical configuration mismatch.")

    x, y, ids, strata = b2.load_sample(h5)
    with b2.h5py.File(h5, "r") as f:
        rows, _ = fixed_sample(f["A_dev"][:, :2], 65)
        schema = {name: {"shape": list(f[name].shape), "dtype": str(f[name].dtype)}
                  for name in ("A_dev", "W_dev", "X_s_dev", "T_dev")}
    np.testing.assert_array_equal(rows, ids.h5_row)
    baseline_oof = read_csv(baseline / "predictions_oof.csv")
    pilot.physics.verify_baseline(old_cfg, baseline_oof, ids, y, strata, h5, baseline)
    if ids.h5_row.duplicated().any() or not ids.groupby(FLIGHT).size().eq(64).all():
        raise ValueError("Nonunique HDF5 IDs or unexpected flight row counts.")
    if ids.groupby("engine").size().to_dict() != dict.fromkeys(b2.ENGINES, 4160):
        raise ValueError("Unexpected fold composition.")

    archive = read_csv(healthy / "predictions_oof.csv")
    coverage = read_csv(healthy / "coverage_rows.csv")
    residual = read_csv(healthy / "sensor_residuals_oof.csv")
    for frame in (archive, coverage, residual):
        pd.testing.assert_frame_equal(frame[KEYS], ids[KEYS], check_dtype=False)
    np.testing.assert_array_equal(archive[[f"actual_{t}" for t in TARGETS]], y)
    for t in TARGETS:
        np.testing.assert_array_equal(
            archive[pilot.prediction_col(ARCHIVE["A"], t)], baseline_oof[f"pred_{t}"]
        )

    data = ids.assign(**dict(zip(b2.W, x[:, :len(b2.W)].T)))
    data = data.merge(coverage[KEYS + ["distance_k", "distance_threshold", "remote", "outside_any"]],
                      on=KEYS, how="left", validate="one_to_one", sort=False)
    pd.testing.assert_frame_equal(data[KEYS], ids[KEYS])
    for j, t in enumerate(TARGETS):
        short = SHORT[t]
        data[short] = y[:, j]
        for model, tag in ARCHIVE.items():
            data[f"{model}_{short}"] = archive[pilot.prediction_col(tag, t)]

    folds = []
    checksum_paths = [
        baseline / "config.json", baseline / "predictions_oof.csv", baseline / "sampling_cycles.csv",
        healthy / "experiment_config.json", healthy / "predictions_oof.csv", healthy / "coverage_rows.csv",
        healthy / "sensor_residuals_oof.csv", healthy / "metrics_macro.csv", robustness / "config.json",
        root / "b2_healthy_audit" / "METHODEN_AUDIT_DS05.md",
        Path(__file__), Path(pilot.__file__), Path(b2.__file__), root / "robust_healthy_b2_ds05.py"
    ]
    for train, held in b2.LeaveOneGroupOut().split(x, groups=ids.engine):
        engine, = np.unique(ids.engine.iloc[held])
        split = {"held_out_engine": int(engine), "train_engines": sorted(ids.engine.iloc[train].unique().tolist()),
                 "n_train": len(train), "n_evaluated": len(held)}
        path = robustness / "checkpoints" / f"R_65_w10_k15_e{engine}.csv.gz"
        saved = read_csv(path)
        pd.testing.assert_frame_equal(saved[KEYS], ids.iloc[held][KEYS].reset_index(drop=True))
        checksum_paths.append(path)
        for t in TARGETS:
            for model in ARCHIVE:
                np.testing.assert_allclose(saved[f"{model}_{t}"], data[f"{model}_{SHORT[t]}"].iloc[held],
                                           rtol=0, atol=1e-12)
        sd = y[train].std(axis=0)
        data.loc[held, "fold"] = int(engine)
        for j, short in enumerate(SHORT.values()):
            data.loc[held, f"sigma_{short}"] = sd[j]
            data.loc[held, f"train_min_{short}"] = y[train, j].min()
            data.loc[held, f"train_max_{short}"] = y[train, j].max()
        folds.append(dict(split, target_population_sd=dict(zip(TARGETS, sd))))
    if [{k: f[k] for k in old_cfg["folds"][0]} for f in folds] != old_cfg["folds"]:
        raise ValueError("Outer LOEO splits differ from saved folds.")
    if data.isna().any().any() or not np.isfinite(data.select_dtypes("number")).all().all():
        raise ValueError("Missing or non-finite matched data.")
    data["fold"] = data["fold"].astype(int)
    data["engine_group"] = np.where(data.engine <= 4, "1–4", "5–6")

    cfg = {
        "dataset": {"path": str(h5), "bytes": h5.stat().st_size, "approved_development_blocks": schema,
                    "targets_zero_based": [4, 5], "metadata_zero_based": [0, 1]},
        "source_sha256": {str(path): sha256(path.read_bytes()).hexdigest() for path in checksum_paths},
        "row_audit_file": "evaluation_rows.csv", "folds": folds,
        "verified": ["legacy and fixed-65 sample rows identical", "unique zero-based HDF5 row IDs",
                     "A, R, truth, residuals and coverage have the same row order",
                     "A matches baseline and A/R match robustness pilot"],
        "features_A": list(old_cfg["features"]),
        "features_R": list(b2.W) + [f"residual_{s}" for s in b2.SENSORS],
        "targets": TARGETS, "model_params": old_cfg["model_params"],
        "sample": old_cfg["sampling"], "reference_k": 15, "reference_cycle_max": 10,
        "reference_engines_training_validation": [4, 5],
        "target_transform": "StandardScaler fit separately per target on training rows only",
        "target_support": {"anchor_atol": ANCHOR_ATOL, "min_contrast_gap": CONTRAST_GAP,
                           "eligible_engine_pairs": "different engines only, each flight pair unordered",
                           "W_scaler": "standard scaler on all W rows of the five outer training engines",
                           "W_metric": "Euclidean on four standardized columns, both LOEO directions",
                           "W_caliper": CALIPER, "minimum_distinct_row_pairs_each_direction": MIN_W_PAIRS,
                           "W_matching": "maximum cardinality bipartite matching within caliper, no row reuse within a flight contrast",
                           "flight_disjoint_count": "deterministic greedy lower bound by sorted (engine, cycle) pairs",
                           "relative_life_span_caliper_for_secondary_diagnostic": LIFE_FRACTION_CALIPER,
                           "context": "fixed effects of engine and life stage not identified"},
        "error_support": {"bins_labels": BAND_LABELS, "eff_cuts": [-.02, -.01],
                          "flow_cuts": [STRONG_FLOW, -.02, -.01],
                          "strong_flow_cut": STRONG_FLOW, "strong_flow_sub_band_cut": -.05,
                          "min_engines_per_cell": MIN_CELL_ENGINES, "min_flights_per_cell": MIN_CELL_FLIGHTS},
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                     "scipy": scipy_version, "sklearn": b2.sklearn.__version__, "h5py": b2.h5py.__version__},
    }
    write_csv(data, out / "evaluation_rows.csv")
    (out / "config_and_data_audit.json").write_text(json.dumps(cfg, ensure_ascii=False, indent=2),
                                                  encoding="utf-8")
    print("Input audit complete. 24,960 identical rows and six folds.", flush=True)
    return data, x, y, residual, cfg


def correlations(x, y):
    x, y = pd.Series(np.asarray(x)), pd.Series(np.asarray(y))
    if len(x) < 3 or x.nunique() < 2 or y.nunique() < 2:
        return np.nan, np.nan
    return x.corr(y), x.rank().corr(y.rank())


def flight_targets(data):
    g = data.groupby(FLIGHT, sort=True)
    flight = g[["eff", "flow"]].mean().reset_index()
    variations = g[["eff", "flow"]].max() - g[["eff", "flow"]].min()
    flight[["eff_within_range", "flow_within_range"]] = variations.to_numpy()
    flight["life_fraction"] = flight.groupby("engine")["cycle"].transform(
        lambda c: (c - c.min()) / (c.max() - c.min())
    )
    flight["engine_group"] = np.where(flight.engine <= 4, "1–4", "5–6")
    # Preserve exact observed labels for constant-in-flight targets (no arithmetic rounding).
    for t in SHORT.values():
        constant = flight[f"{t}_within_range"].eq(0)
        flight.loc[constant, t] = g[t].first().to_numpy()[constant]
    return flight


def matched_rows(scaled_w, row_a, row_b):
    distance = cdist(scaled_w[row_a], scaled_w[row_b])
    partner = maximum_bipartite_matching(csr_matrix(distance <= CALIPER), perm_type="column")
    use = np.flatnonzero(partner >= 0)
    return use, partner[use], distance[use, partner[use]], distance.min()


def contrasts(data, flight):
    # W scalers are fitted before evaluating any target contrast.
    scaled_w = {engine: b2.StandardScaler().fit(
        data.loc[data.engine.ne(engine), list(b2.W)]
    ).transform(data[list(b2.W)]) for engine in b2.ENGINES}
    g = data.groupby(FLIGHT, sort=True)
    index_groups = g.indices
    preds = {f"{m}_{t}": data[f"{m}_{t}"].to_numpy() for m in ARCHIVE for t in SHORT.values()}
    flight_preds = g[list(preds)].mean()
    predicted_in_flight = {c: flight_preds[c].to_dict() for c in preds}
    target_rows = {t: data[t].to_numpy() for t in SHORT.values()}
    records, pairs = [], []
    def register(a, b, anchor, contrast):
        ea, eb = int(a.engine), int(b.engine)
        key_a, key_b = (ea, int(a.cycle)), (eb, int(b.cycle))
        row_a, row_b = index_groups[key_a], index_groups[key_b]
        diff = getattr(b, contrast) - getattr(a, contrast)
        entry = {"anchor": anchor, "contrast": contrast, "engine_a": ea, "cycle_a": key_a[1],
                 "engine_b": eb, "cycle_b": key_b[1], "between_groups": a.engine_group != b.engine_group,
                 "life_fraction_a": a.life_fraction, "life_fraction_b": b.life_fraction,
                 "anchor_a": getattr(a, anchor), "anchor_b": getattr(b, anchor),
                 "contrast_a": getattr(a, contrast), "contrast_b": getattr(b, contrast),
                 "anchor_delta_b_minus_a": getattr(b, anchor) - getattr(a, anchor),
                 "contrast_delta_b_minus_a": diff, "target_space_support": True}
        for m in ARCHIVE:
            for t, label in ((anchor, "anchor"), (contrast, "contrast")):
                p = predicted_in_flight[f"{m}_{t}"]
                entry[f"{m}_{label}_delta_unconditional"] = p[key_b] - p[key_a]

        matches = {}
        for engine, suffix in ((ea, "a"), (eb, "b")):
            i, j, d, minimum = matched_rows(scaled_w[engine], row_a, row_b)
            matches[suffix] = (i, j, d)
            entry[f"matched_rows_fold_{suffix}"] = len(d)
            entry[f"min_w_distance_fold_{suffix}"] = minimum
            entry[f"mean_matched_w_distance_fold_{suffix}"] = d.mean() if len(d) else np.nan
            entry[f"max_matched_w_distance_fold_{suffix}"] = d.max() if len(d) else np.nan
        supported = min(entry["matched_rows_fold_a"], entry["matched_rows_fold_b"]) >= MIN_W_PAIRS
        entry["W_support"] = supported
        entry["W_phase_support"] = supported and abs(a.life_fraction - b.life_fraction) <= LIFE_FRACTION_CALIPER
        pair_id = len(records) + 1
        entry["contrast_id"] = pair_id
        for suffix, (i, j, d) in matches.items():
            if supported:
                matched_a, matched_b = row_a[i], row_b[j]
                for h_a, h_b, dist in zip(data.h5_row.iloc[matched_a], data.h5_row.iloc[matched_b], d):
                    pairs.append((pair_id, suffix, h_a, h_b, dist))
                for t, label in ((anchor, "anchor"), (contrast, "contrast")):
                    y = target_rows[t]
                    entry[f"true_{label}_delta_W_fold_{suffix}"] = (y[matched_b] - y[matched_a]).mean()
                    for m in ARCHIVE:
                        p = preds[f"{m}_{t}"]
                        entry[f"{m}_{label}_delta_W_fold_{suffix}"] = (p[matched_b] - p[matched_a]).mean()
        for m in ARCHIVE:
            entry[f"{m}_direction_correct_unconditional"] = bool(diff * entry[f"{m}_contrast_delta_unconditional"] > 0)
            if supported:
                p = np.mean([entry[f"{m}_contrast_delta_W_fold_{suffix}"] for suffix in matches])
                y = np.mean([entry[f"true_contrast_delta_W_fold_{suffix}"] for suffix in matches])
                entry[f"{m}_direction_correct_W"] = bool(p * y > 0)
                entry[f"{m}_recovered_W_fraction"] = p / y
        records.append(entry)

    for a, b in combinations(flight.itertuples(index=False), 2):
        if a.engine == b.engine:
            continue
        for anchor, contrast in (("eff", "flow"), ("flow", "eff")):
            if abs(getattr(b, anchor) - getattr(a, anchor)) <= ANCHOR_ATOL and abs(
                getattr(b, contrast) - getattr(a, contrast)
            ) >= CONTRAST_GAP:
                register(a, b, anchor, contrast)
    return pd.DataFrame(records), pd.DataFrame(
        pairs, columns=["contrast_id", "held_fold_side", "h5_row_a", "h5_row_b", "W_distance"]
    )


def support_tables(flights, pairs):
    scopes = {"all": flights, "1–4": flights.loc[flights.engine.le(4)],
              "5–6": flights.loc[flights.engine.ge(5)]}
    scopes.update({str(e): f for e, f in flights.groupby("engine")})
    summaries = []
    for scope, f in scopes.items():
        pearson, spearman = correlations(f.eff, f.flow)
        row = dict(scope=scope, n_flights=len(f), n_engines=f.engine.nunique(),
                   pearson=pearson, spearman=spearman,
                   eff_phase_spearman=correlations(f.eff, f.life_fraction)[1],
                   flow_phase_spearman=correlations(f.flow, f.life_fraction)[1])
        for t in SHORT.values():
            row.update({f"{t}_min": f[t].min(), f"{t}_max": f[t].max(),
                        f"{t}_nonconstant_flights": int(f[f"{t}_within_range"].gt(0).sum()),
                        f"{t}_max_within_flight_range": f[f"{t}_within_range"].max()})
        summaries.append(row)
    summary = pd.DataFrame(summaries)
    contrast_summaries = []
    pair_scopes = ["all", "within_1–4", "within_5–6", "between_groups", *map(str, b2.ENGINES)]
    for scope in pair_scopes:
        if scope in ("within_1–4", "within_5–6"):
            p = pairs.loc[pairs.engine_a.le(4) & pairs.engine_b.le(4)] if scope == "within_1–4" else pairs.loc[
                pairs.engine_a.ge(5) & pairs.engine_b.ge(5)]
        elif scope == "between_groups":
            p = pairs.loc[pairs.between_groups]
        elif scope == "all":
            p = pairs
        else:
            p = pairs.loc[pairs.engine_a.eq(int(scope)) | pairs.engine_b.eq(int(scope))]
        for t in SHORT.values():
            for mode in ("unconditional", "W", "W_phase"):
                use = p.loc[p.contrast.eq(t)]
                if mode != "unconditional":
                    use = use.loc[use[f"{mode}_support"]]
                direction_mode = "unconditional" if mode == "unconditional" else "W"
                side_a = list(zip(use.engine_a, use.cycle_a))
                side_b = list(zip(use.engine_b, use.cycle_b))
                if scope.isdigit():
                    engine = int(scope)
                    involving = {side for side in side_a + side_b if side[0] == engine}
                    partners = {side for side in side_a + side_b if side[0] != engine}
                else:
                    involving, partners = set(), set()
                nodes = set(side_a + side_b)
                claimed = set()
                for a, b in sorted(zip(side_a, side_b)):
                    if a not in claimed and b not in claimed:
                        claimed.update((a, b))
                disjoint = len(claimed) // 2
                known = len(use) and len(nodes) >= MIN_CELL_FLIGHTS
                contrast_summaries.append(dict(
                    scope=scope, contrast=t, mode=mode, n_pairs=len(use),
                    n_engines=len({flight[0] for flight in nodes}),
                    n_engine_pairs=len(set(zip(use.engine_a, use.engine_b))),
                    n_distinct_flights=len(nodes), n_flight_disjoint_pairs=disjoint,
                    n_own_flights=len(involving), n_partner_flights=len(partners),
                    n_partner_engines=len({flight[0] for flight in partners}),
                    support="deskriptiv" if known else "unzureichend",
                    A_correct_direction=use[f"A_direction_correct_{direction_mode}"].eq(True).sum(),
                    R_correct_direction=use[f"R_direction_correct_{direction_mode}"].eq(True).sum()
                ))
    counts = pd.DataFrame(contrast_summaries)
    own = counts.loc[counts.scope.isin(summary.scope)].pivot(
        index="scope", columns=["contrast", "mode"], values=["n_pairs", "n_distinct_flights",
                                                             "n_partner_engines", "n_own_flights"]
    )
    own.columns = ["_".join(fields) for fields in own.columns]
    return summary.merge(own.reset_index(), on="scope", how="left", validate="one_to_one"), counts


def score(error):
    return dict(zip(METRICS, (np.abs(error).mean(), np.sqrt(np.square(error).mean()), np.mean(error))))


def model_errors(data, model):
    d = data.copy()
    for t in SHORT.values():
        d[f"error_{t}"] = d[f"{model}_{t}"] - d[t]
        d[f"normalized_{t}"] = d[f"error_{t}"] / d[f"sigma_{t}"]
    return d


def metric_fields(d):
    return {f"{t}_{key}": v for t in SHORT.values() for key, v in score(d[f"error_{t}"]).items()}


def error_summary(data, model):
    d = model_errors(data, model)
    flight_rows, engine_rows = [], []
    for (engine, cycle), f in d.groupby(FLIGHT):
        flight_rows.append(dict(model=model, engine=engine, cycle=cycle, n_rows=len(f),
                                true_eff=f.eff.mean(), true_flow=f.flow.mean(),
                                far_fraction=f.remote.mean(), **metric_fields(f)))
    flights = pd.DataFrame(flight_rows)
    scopes = {"all": d, "1–4": d.loc[d.engine.le(4)], "5–6": d.loc[d.engine.ge(5)]}
    scopes.update({str(e): s for e, s in d.groupby("engine")})
    for key, s in scopes.items():
        standardized = s.groupby(FLIGHT)[["normalized_eff", "normalized_flow", "eff", "flow"]].mean()
        row = dict(model=model, scope=key, n_rows=len(s), n_engines=s.engine.nunique(),
                   n_flights=len(standardized), **metric_fields(s))
        for mode, subset, a, b in (
            ("row_raw", s, "error_eff", "error_flow"),
            ("row_fold_scaled", s, "normalized_eff", "normalized_flow"),
            ("flight_raw", s.groupby(FLIGHT)[["error_eff", "error_flow"]].mean(), "error_eff", "error_flow"),
            ("flight_fold_scaled", standardized, "normalized_eff", "normalized_flow"),
            ("flight_eff_error_vs_true_flow", standardized, "normalized_eff", "flow"),
            ("flight_flow_error_vs_true_eff", standardized, "normalized_flow", "eff"),
        ):
            row[f"pearson_{mode}"], row[f"spearman_{mode}"] = correlations(subset[a], subset[b])
        if key == "all":
            centered = standardized[["normalized_eff", "normalized_flow"]] - standardized.groupby("engine")[
                ["normalized_eff", "normalized_flow"]].transform("mean")
            row["pearson_flight_fold_scaled_engine_centered"], row[
                "spearman_flight_fold_scaled_engine_centered"] = correlations(centered.normalized_eff,
                                                                             centered.normalized_flow)
        for t in SHORT.values():
            f = s.groupby(FLIGHT)[f"error_{t}"].mean()
            row.update({f"{t}_flight_{k}": v for k, v in score(f).items()})
        engine_rows.append(row)
    return pd.DataFrame(engine_rows), flights


def error_regions(data, models):
    cells, coverage = [], []
    for model in models:
        d = model_errors(data, model)
        d["eff_bin"] = pd.cut(d.eff, BINS["eff"], labels=BAND_LABELS["eff"])
        d["flow_bin"] = pd.cut(d.flow, BINS["flow"], labels=BAND_LABELS["flow"])
        if model in ARCHIVE:
            for group, g in d.groupby("engine_group"):
                for e in BAND_LABELS["eff"]:
                    for f in BAND_LABELS["flow"]:
                        part = g.loc[g.eff_bin.eq(e) & g.flow_bin.eq(f)]
                        n_flights = len(part[FLIGHT].drop_duplicates())
                        n_engines = part.engine.nunique()
                        supported = n_flights >= MIN_CELL_FLIGHTS and n_engines >= MIN_CELL_ENGINES
                        row = dict(model=model, group=group, eff_bin=e, flow_bin=f, n_rows=len(part),
                                   n_flights=n_flights, n_engines=n_engines, support=bool(supported))
                        if supported:
                            ag = part.groupby(FLIGHT)[["normalized_eff", "normalized_flow"]].mean()
                            row.update(metric_fields(part))
                            row.update({f"mean_fold_scaled_bias_{t}": ag[f"normalized_{t}"].mean()
                                        for t in SHORT.values()})
                        cells.append(row)
        for engine, g in d.groupby("engine"):
            masks = {
                "non_strong": g.flow.gt(STRONG_FLOW), "strong": g.flow.le(STRONG_FLOW),
                "strong_moderate": g.flow.gt(-.05) & g.flow.le(STRONG_FLOW),
                "strong_more_negative": g.flow.le(-.05)
            }
            for severity, mask in masks.items():
                for cover, flag in (("all", np.ones(len(g), dtype=bool)), ("near", ~g.remote), ("remote", g.remote)):
                    part = g.loc[mask & flag]
                    outside = part.flow.lt(part.train_min_flow) | part.flow.gt(part.train_max_flow)
                    row = dict(model=model, engine=engine, flow_severity=severity, coverage=cover,
                               n_rows=len(part), n_flights=part.cycle.nunique(),
                               n_outside_train_flow=int(outside.sum()))
                    if not part.empty:
                        row.update(metric_fields(part))
                        row.update({"mean_true_flow": part.flow.mean(), "min_true_flow": part.flow.min(),
                                    "max_true_flow": part.flow.max(),
                                    "median_distance_to_threshold_ratio": (part.distance_k / part.distance_threshold).median()})
                        flight_err = part.groupby("cycle")[["error_eff", "error_flow"]].mean()
                        row["pearson_flight_errors"], row["spearman_flight_errors"] = correlations(
                            flight_err.error_eff, flight_err.error_flow
                        )
                    coverage.append(row)
    return pd.DataFrame(cells), pd.DataFrame(coverage)


def analyze_existing(data, root, out):
    flights = flight_targets(data)
    pairs, rows = contrasts(data, flights)
    target_summary, overlap_summary = support_tables(flights, pairs)
    tables = [error_summary(data, m) for m in ARCHIVE]
    engines, errors_by_flight = (pd.concat(parts, ignore_index=True) for parts in zip(*tables))
    pilot_macro = read_csv(root / "b2_healthy" / "metrics_macro.csv")
    pilot_by_engine = engines.loc[engines.scope.isin(list(map(str, b2.ENGINES)))].groupby("model").mean(numeric_only=True)
    for m, tag in ARCHIVE.items():
        for t in TARGETS:
            archived = pilot_macro.loc[pilot_macro.variant.eq(tag) & pilot_macro.target.eq(t), list(METRICS)].iloc[0]
            reproduced = pilot_by_engine.loc[m, [f"{SHORT[t]}_{k}" for k in METRICS]]
            np.testing.assert_allclose(reproduced, archived, atol=1e-15, rtol=0)
    cells, coverage = error_regions(data, ARCHIVE)
    outputs = {"target_flights": flights, "target_support_by_engine": target_summary,
               "target_overlap_matched": pairs, "target_overlap_matched_rows": rows,
               "target_overlap_summary": overlap_summary, "cross_target_errors_by_engine": engines,
               "cross_target_errors_by_flight": errors_by_flight, "cross_target_error_cells": cells,
               "cross_target_error_coverage": coverage}
    for name, table in outputs.items():
        write_csv(table, out / f"{name}.csv")
    print("Phases 1 and 2 complete. Historical A/R MAE, RMSE and Bias independently verified.", flush=True)


def fit_separate(data, x, y, old_residuals, cfg, out):
    checks = out / "single_forest_folds"
    checks.mkdir(exist_ok=True)
    w, sensors = x[:, :len(b2.W)], x[:, len(b2.W):]
    predictors = [f"{m}_single_{t}" for m in ARCHIVE for t in SHORT.values()]
    saved_folds = []
    for train, held in b2.LeaveOneGroupOut().split(x, groups=data.engine):
        engine, = np.unique(data.engine.iloc[held])
        path = checks / f"engine_{engine}.csv"
        d = data.iloc[held][KEYS].reset_index(drop=True)
        if path.exists():
            previous = read_csv(path)
            pd.testing.assert_frame_equal(previous[KEYS], d)
            if not np.isfinite(previous[predictors]).all().all():
                raise ValueError(f"Invalid cached predictions for Engine {engine}.")
            saved_folds.append(previous)
            continue
        a, b, diag, _ = pilot.evaluate_reference(w, sensors, data[KEYS], train, held)
        np.testing.assert_allclose(b, old_residuals.iloc[held][list(b2.SENSORS)], rtol=0, atol=1e-12)
        np.testing.assert_allclose(diag.distance_k, data.distance_k.iloc[held], rtol=0, atol=1e-12)
        np.testing.assert_array_equal(diag.remote, data.remote.iloc[held])
        features = {"R": (np.column_stack([w[train], a]), np.column_stack([w[held], b])),
                    "A": (x[train], x[held])}
        for m, (fit_x, predict_x) in features.items():
            for j, t in enumerate(SHORT.values()):
                d[f"{m}_single_{t}"] = pilot.predict_rf(
                    fit_x, y[train, j], predict_x, cfg["model_params"]
                ).reshape(-1)
                print(f"Engine {engine}, {m} separate {t} completed.", flush=True)
        if not np.isfinite(d[predictors]).all().all():
            raise ValueError(f"Nonfinite separate forecasts for Engine {engine}.")
        write_csv(d, path)
        saved_folds.append(d)
    predictions = pd.concat(saved_folds).sort_values("h5_row").reset_index(drop=True)
    pd.testing.assert_frame_equal(predictions[KEYS], data[KEYS])
    write_csv(predictions, out / "single_forest_predictions_oof.csv")
    return data.merge(predictions, on=KEYS, validate="one_to_one", sort=False)


def run(root, out, omit_training):
    out.mkdir(parents=True, exist_ok=True)
    data, x, y, residuals, cfg = audit_inputs(root, out)
    analyze_existing(data, root, out)
    if not omit_training:
        fit_separate(data, x, y, residuals, cfg, out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=Path(__file__).parent)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--omit-training", action="store_true")
    args = cli.parse_args()
    run(args.root.resolve(), args.out.resolve(), args.omit_training)
