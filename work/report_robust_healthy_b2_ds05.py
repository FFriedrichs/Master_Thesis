"""Summarize paired DS05 results by engine, flight, coverage and flow severity."""
import argparse
from itertools import product
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from robust_healthy_b2_ds05 import b2, WINDOWS, NEIGHBORS, PILOT, write_csv

METRICS = ["MAE_A", "RMSE_A", "Bias_A", "MAE_R", "RMSE_R", "Bias_R"]
DESIGN = ["budget", "evaluation", "window", "k", "variant", "target"]


def gains(frame):
    for score in ("MAE", "RMSE"):
        frame[f"{score}_gain_pct"] = 100 * (1 - frame[f"{score}_R"] / frame[f"{score}_A"])
    frame["Bias_R_minus_A"] = frame["Bias_R"] - frame["Bias_A"]
    return frame


def scores(errors):
    result = {}
    for model, column in errors.items():
        result.update({f"MAE_{model}": column.abs().mean(),
                       f"RMSE_{model}": np.sqrt(column.pow(2).mean()),
                       f"Bias_{model}": column.mean()})
    return result


def score_groups(errors, keys):
    grouped = errors.groupby(keys, sort=True)
    table = grouped[["A", "R"]].agg(["mean", lambda x: x.abs().mean(), lambda x: np.sqrt(x.pow(2).mean())])
    table.columns = [f"{stat}_{model}" for model in ("A", "R") for stat in ("Bias", "MAE", "RMSE")]
    table["n"] = grouped.size()
    return table.reset_index()


def reference_audit(refs, sample):
    for key, frame in refs.groupby(["budget", "window", "k", "engine"]):
        budget, window, k, held = key
        eligible = set(b2.ENGINES) - {held}
        purposes = {"held_R", *(f"train_engine_{e}" for e in eligible)}
        if (budget, window, k) == (65, *PILOT):
            purposes.update(f"held_R4_omit{e}" for e in eligible)
        if set(frame["purpose"]) != purposes:
            raise ValueError(f"Incomplete reference pools in {key}.")
    for key, frame in refs.groupby(["budget", "window", "k", "engine", "purpose"]):
        budget, window, k, held, purpose = key
        eligible = set(b2.ENGINES) - {held}
        if purpose.startswith(("train_engine_", "held_R4_omit")):
            omitted = int(purpose[-1])
            eligible.remove(omitted)
        elif purpose != "held_R":
            raise ValueError(f"Unknown reference purpose {purpose}.")
        if set(frame["reference_engine"]) != eligible or len(frame) != len(eligible):
            raise ValueError(f"Reference leakage or wrong size in {key}.")
        expected = sample.loc[(sample.budget == budget) & (sample.cycle <= window)
                              & sample.engine.isin(eligible)].groupby("engine").agg(
            n=("selected_rows", "sum"), cycles=("cycle", "size"),
            first_cycle=("cycle", "min"), last_cycle=("cycle", "max")
        )
        pd.testing.assert_frame_equal(
            frame.set_index("reference_engine")[expected.columns].sort_index().rename_axis("engine"),
            expected
        )


def tables(out):
    folder = out / "checkpoints"
    paths = sorted(folder.glob("R_*_e*.csv.gz"))
    expected = {(65, win, k, e) for win, k, e in product(WINDOWS, NEIGHBORS, b2.ENGINES)}
    expected.update((50, *PILOT, e) for e in b2.ENGINES)
    if len(paths) != len(expected):
        raise ValueError(f"Expected {len(expected)} checkpoints, found {len(paths)}.")
    reference_rows = pd.concat([pd.read_csv(p) for p in sorted(folder.glob("R_*_e*_refs.csv"))])
    sample = pd.read_csv(out / "sampling_cycles.csv")
    reference_audit(reference_rows, sample)
    pilots = {e: pd.read_csv(folder / f"R_65_w10_k15_e{e}.csv.gz", float_precision="round_trip")
              .set_index("h5_row") for e in b2.ENGINES}
    engines, flights, flight_means, subsets, coverage = [], [], [], [], []
    for path in paths:
        combined = pd.read_csv(path, float_precision="round_trip")
        budget, window, k, engine = (combined[c].iat[0] for c in ("budget", "window", "k", "engine"))
        expected.remove((budget, window, k, engine))
        variants = [c.removesuffix(f"_{b2.TARGETS[0]}") for c in combined if c.startswith("R")
                    and c.endswith(f"_{b2.TARGETS[0]}")]
        if len(variants) != (7 if (budget, window, k) == (65, *PILOT) else 1):
            raise ValueError(f"Missing prediction variants in {path.name}.")
        for evaluation in ((65,) if budget == 65 else (65, 50)):
            f = combined.loc[combined[f"eval{evaluation}"]].copy()
            if f.h5_row.duplicated().any():
                raise ValueError(f"Repeated HDF5 row in {path.name}.")
            expected_cycles = sample.loc[(sample.budget == evaluation) & (sample.engine == engine),
                                         "cycle"].sort_values().tolist()
            actual_counts = f.groupby("cycle").size()
            if list(actual_counts.index) != expected_cycles or not actual_counts.eq(b2.ROWS_PER_CYCLE).all():
                raise ValueError(f"Incorrect evaluation sample in {path.name}.")
            if evaluation == 65:
                pd.testing.assert_index_equal(pd.Index(f.h5_row), pilots[engine].index)
                for target in b2.TARGETS:
                    np.testing.assert_array_equal(f[f"actual_{target}"],
                                                  pilots[engine][f"actual_{target}"])
                    if budget == 65:
                        np.testing.assert_array_equal(f[f"A_{target}"], pilots[engine][f"A_{target}"])
            tags = dict(budget=budget, evaluation=evaluation, window=window, k=k, engine=engine)
            late = f.cycle >= f.cycle.max() - .15 * (f.cycle.max() - f.cycle.min())
            severe = f.actual_HPC_flow_mod <= -.04
            outside_flow = ~f.actual_HPC_flow_mod.between(f.train_min_HPC_flow_mod,
                                                          f.train_max_HPC_flow_mod)
            for variant in variants:
                this = dict(tags, variant=variant)
                diag = "R" if variant == "R4_mean" else variant
                have_own_coverage = variant != "R4_mean"
                remote = f[f"{diag}_remote"]
                masks = {"all": np.ones(len(f), dtype=bool), "early": f.cycle <= window,
                         "late": late, "strong_flow": severe}
                if have_own_coverage:
                    for region, selected in masks.items():
                        group = f.loc[selected]
                        if not group.empty:
                            coverage.append(dict(
                                this, subset=region, n=len(group), flights=group.cycle.nunique(),
                                remote_n=int(group[f"{diag}_remote"].sum()),
                                outside_n=int(group[f"{diag}_outside"].sum()),
                                distance_median=group[f"{diag}_distance"].median(),
                                distance_p95=group[f"{diag}_distance"].quantile(.95),
                                threshold=group[f"{diag}_threshold"].iat[0]
                            ))
                for target in b2.TARGETS:
                    this_target = dict(this, target=target)
                    actual = f[f"actual_{target}"]
                    errors = pd.DataFrame({"A": f[f"A_{target}"] - actual,
                                           "R": f[f"{variant}_{target}"] - actual,
                                           "cycle": f.cycle})
                    engines.append(dict(this_target, n=len(f), flights=f.cycle.nunique(), **scores(errors[["A", "R"]])))
                    by_flight = score_groups(errors, "cycle")
                    flights.append(by_flight.assign(**this_target))
                    errors_of_means = errors.groupby("cycle")[["A", "R"]].mean()
                    flight_means.append(dict(this_target, n=len(errors_of_means), **scores(errors_of_means)))
                    regions = {"near": ~remote, "remote": remote,
                               "late": late, "late_near": late & ~remote, "late_remote": late & remote}
                    if evaluation == 65 and variant == "R":
                        remote_pilot = f.h5_row.map(pilots[engine]["R_remote"])
                        regions.update({"near_pilot": ~remote_pilot, "remote_pilot": remote_pilot})
                    if target == "HPC_flow_mod":
                        regions.update({"strong_flow": severe, "strong_flow_near": severe & ~remote,
                                        "strong_flow_remote": severe & remote,
                                        "strong_flow_inside": severe & ~outside_flow,
                                        "strong_flow_outside": severe & outside_flow})
                        if evaluation == 65 and variant == "R":
                            regions.update({"strong_flow_near_pilot": severe & ~remote_pilot,
                                            "strong_flow_remote_pilot": severe & remote_pilot})
                    for region, chosen in regions.items():
                        part = errors.loc[chosen]
                        row = dict(this_target, subset=region, n=len(part), flights=part.cycle.nunique())
                        if not part.empty:
                            row.update(scores(part[["A", "R"]]))
                        subsets.append(row)
    if expected:
        raise ValueError(f"Missing model settings {expected}.")
    engines = gains(pd.DataFrame(engines))
    flights = gains(pd.concat(flights, ignore_index=True))
    flight_means = gains(pd.DataFrame(flight_means))
    engine_summary = engines.loc[engines.variant.isin(["R", "R4_mean"])]
    flight_summary = flights.loc[flights.variant.isin(["R", "R4_mean"])]
    flight_means_summary = flight_means.loc[flight_means.variant.isin(["R", "R4_mean"])]
    macro = gains(engine_summary.groupby(DESIGN, sort=False)[METRICS].mean().reset_index())
    macro_flight = gains(flight_means_summary.groupby(DESIGN, sort=False)[METRICS].mean().reset_index())
    for name, summary_rows in (("engine", engine_summary), ("flight", flight_summary)):
        wins = summary_rows.assign(MAE_win=summary_rows.MAE_R < summary_rows.MAE_A,
                                   RMSE_win=summary_rows.RMSE_R < summary_rows.RMSE_A)
        summary = wins.groupby(DESIGN).agg(
            **{f"n_{name}s": ("MAE_win", "size"), f"{name}_MAE_wins": ("MAE_win", "sum"),
               f"{name}_RMSE_wins": ("RMSE_win", "sum")}
        ).reset_index()
        macro = macro.merge(summary, on=DESIGN, validate="one_to_one")
    coverage = pd.DataFrame(coverage)
    coverage["remote_pct"] = 100 * coverage.remote_n / coverage.n
    coverage["outside_pct"] = 100 * coverage.outside_n / coverage.n

    four = engines.loc[engines.variant.str.startswith("R4_omit")].copy()
    four["omitted"] = four.variant.str[-1].astype(int)
    four = four.merge(engines.query("budget == 65 and window == 10 and k == 15 and variant == 'R'")[
        ["engine", "target", "MAE_R", "RMSE_R", "Bias_R"]], on=["engine", "target"],
        validate="many_to_one", suffixes=("", "5"))
    for metric in ("MAE", "RMSE", "Bias"):
        four[f"{metric}_R4_minus_R5"] = four[f"{metric}_R"] - four[f"{metric}_R5"]
    four_scores = [*METRICS, "MAE_R5", "RMSE_R5", "Bias_R5",
                   "MAE_R4_minus_R5", "RMSE_R4_minus_R5", "Bias_R4_minus_R5"]
    four_macro = gains(four.groupby("target")[four_scores].mean().reset_index())
    return {"metrics_by_engine": engines, "metrics_by_flight": flights,
            "metrics_flight_means_by_engine": flight_means, "metrics_macro": macro,
            "metrics_flight_means_macro": macro_flight, "metrics_by_subset": gains(pd.DataFrame(subsets)),
            "coverage_by_engine": coverage, "reference_counts": reference_rows,
            "four_reference_comparison": four, "four_reference_macro": four_macro}


def plot(data, out):
    macro = data["metrics_macro"].query("budget == 65 and variant == 'R'")
    fig, axes = plt.subplots(1, 2, figsize=(7.8, 3.8), layout="constrained")
    lo = min(0, macro.MAE_gain_pct.min())
    hi = max(60, macro.MAE_gain_pct.max())
    for axis, target, label in zip(axes, b2.TARGETS, ("HPC Efficiency", "HPC Flow Capacity")):
        values = macro.loc[macro.target.eq(target)].pivot(index="window", columns="k", values="MAE_gain_pct")
        image = axis.imshow(values, vmin=lo, vmax=hi, cmap="Blues")
        for (i, j), val in np.ndenumerate(values.to_numpy()):
            axis.text(j, i, f"{val:.1f}".replace(".", ",") + " %", ha="center", va="center",
                      color="white" if val > lo + .6 * (hi - lo) else "#102239")
        axis.set(title=label, xticks=range(len(values.columns)), xticklabels=values.columns,
                 yticks=range(len(values.index)), yticklabels=values.index, xlabel="KNN-Nachbarn k")
    axes[0].set_ylabel("Erste Flugzyklen")
    fig.colorbar(image, ax=axes, label="Makro-MAE-Verbesserung gegenüber A (%)", shrink=.85)
    fig.savefig(out / "MAE_sensitivity.png", dpi=180)
    plt.close(fig)


def run(out):
    result = tables(out)
    for name, frame in result.items():
        write_csv(frame, out / f"{name}.csv")
    plot(result, out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args().out)
