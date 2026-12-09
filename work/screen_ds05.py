"""Deskriptives Early/Late-Screening für DS05, Engine 1 bis 6.

Das bisherige Matching aus audit_ds05.py bleibt maßgeblich: Dev-Split,
jede 100. Rohzeile ab 0, äußere 15 % der Zyklusspannweite je Engine,
globale Dev-Skalierung, nächste Late-Zeile bei Abstand < 0.35.
Jedes akzeptierte Paar wird für alle Sensoren ausgewertet. Virtuelle
Sensoren, Health-Parameter und Zielwerte werden nicht eingelesen.

Δ = Late − Early. Relatives Δ = 100 * Δ / Early (Early > 0).
Ungültige Sensorwerte werden nur für den jeweiligen Sensor ausgelassen.
Die P05–P95-Bereiche beschreiben die Streuung der gepaarten Differenzen.
Die Hauptauswertung zählt jedes Paar einmal. Der zusätzliche Median
fasst erst je Late-Partner zusammen und gewichtet dann jeden Partner gleich.
"""

import argparse
import json
import sys
from pathlib import Path

import audit_ds05 as audit
import h5py
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy

ENGINES = tuple(range(1, 7))
SENSORS = ("T30/T24", "Nc", "Wf", "P24", "Ps30", "T48")


def matching_balance(pairs, early, late, w, reference_early, reference_late):
    rows = []
    for j, variable in enumerate(audit.CONDITIONS):
        pre_early = w[reference_early, j]
        pre_late = w[reference_late, j]
        pooled_sd = (
            np.sqrt((pre_early.var(ddof=1) + pre_late.var(ddof=1)) / 2)
            if min(len(pre_early), len(pre_late)) > 1 else np.nan
        )
        denominator = pooled_sd if pooled_sd > 0 else np.nan
        delta = w[late, j] - w[early, j]
        summary = audit.stats(delta)
        pairs[f"delta_{variable}"] = delta
        rows.append({
            "variable": variable, **summary,
            "reference_sd": pooled_sd,
            "smd_before": (pre_late.mean() - pre_early.mean()) / denominator,
            "smd_after": summary["mean"] / denominator,
        })
    return rows


def sensor_deltas(pairs, signals, early, late):
    rows = []
    for sensor, values in signals.items():
        start, end = values[early], values[late]
        delta = end - start
        valid = np.isfinite(delta) & (start > 0)
        relative = np.divide(
            100 * delta, start, out=np.full(delta.shape, np.nan), where=valid
        )
        relative[~np.isfinite(relative)] = np.nan
        pairs[f"early_{sensor}"] = start
        pairs[f"late_{sensor}"] = end
        pairs[f"delta_{sensor}"] = delta
        pairs[f"pct_{sensor}"] = relative

        raw_summary = audit.stats(delta)
        pct_summary = audit.stats(relative)
        per_partner = pairs.groupby("late_h5_row")[f"pct_{sensor}"].median().dropna()
        finite = delta[np.isfinite(delta)]
        rows.append({
            "sensor": sensor, **raw_summary,
            "pct_n_valid": pct_summary["n_valid"],
            "pct_median": pct_summary["median"],
            "pct_p05": pct_summary["p05"],
            "pct_p95": pct_summary["p95"],
            "pct_partner_median": per_partner.median(),
            "pct_partner_n": len(per_partner),
            "share_positive": (finite > 0).mean() if finite.size else np.nan,
        })
    return rows


def save_plots(sensors, balance, out):
    fig, axes = plt.subplots(2, 3, sharex=True, figsize=(11, 6), layout="constrained")
    for sensor, ax in zip(SENSORS, axes.flat):
        group = sensors.loc[sensors["sensor"].eq(sensor)].sort_values("engine")
        ax.axhline(0, color="0.5", linewidth=0.8)
        ax.vlines(group["engine"], group["pct_p05"], group["pct_p95"], color="#536e83")
        ax.scatter(group["engine"], group["pct_median"], color="#1d6287", zorder=3)
        ax.set(title=sensor, xticks=ENGINES)
    fig.suptitle("Gepaarte relative Sensoränderung · Median und P05–P95 · Y-Skala je Sensor")
    fig.supxlabel("Engine")
    fig.supylabel("(Late − Early) / Early (%)")
    fig.savefig(out / "sensor_differences.png", dpi=180)
    plt.close(fig)

    panels = [balance.pivot(index="engine", columns="variable", values=key)
              .reindex(index=ENGINES, columns=audit.CONDITIONS).abs()
              for key in ("smd_before", "smd_after")]
    finite = np.concatenate([panel.to_numpy().ravel() for panel in panels])
    finite = finite[np.isfinite(finite)]
    vmax = max(finite.max(), 0.01) if finite.size else 1
    fig, axes = plt.subplots(1, 2, figsize=(8, 4), layout="constrained")
    for ax, panel, title in zip(axes, panels, ("Vor Matching", "Nach Matching")):
        image = ax.imshow(panel, cmap="Blues", vmin=0, vmax=vmax, aspect="auto")
        for (i, j), value in np.ndenumerate(panel.to_numpy()):
            color = "white" if value > vmax * 0.60 else "black"
            ax.text(j, i, f"{value:.3f}" if np.isfinite(value) else "–",
                    ha="center", va="center", color=color)
        ax.set(title=title, xticks=range(len(audit.CONDITIONS)),
               xticklabels=audit.CONDITIONS, yticks=range(len(ENGINES)), yticklabels=ENGINES)
    axes[0].set_ylabel("Engine")
    fig.colorbar(image, ax=axes, label="Absoluter standardisierter Mittelwertunterschied")
    fig.savefig(out / "matching_balance.png", dpi=180)
    plt.close(fig)


def run(h5_path, out):
    with h5py.File(h5_path, "r") as h5:
        unit, cycle = audit.read_columns(h5, "A", ("unit", "cycle")).T
        w = audit.read_columns(h5, "W", audit.CONDITIONS)
        t24, t30, *measured = audit.read_columns(h5, "X_s", ("T24", "T30", *SENSORS[1:])).T
    if not np.isfinite(w).all() or not np.isfinite(cycle).all():
        raise ValueError("Das Matching benötigt endliche Betriebswerte und Flugzyklen.")

    valid = np.isfinite(t24) & np.isfinite(t30) & (t24 > 0) & (t30 > 0)
    tau = np.divide(t30, t24, out=np.full(t24.shape, np.nan), where=valid)
    signals = dict(zip(SENSORS, (tau, *measured)))
    scale = w.std(axis=0, ddof=0)
    scale[scale == 0] = 1
    scaled = w / scale

    pair_tables, quality, balance, sensors = [], [], [], []
    for engine in ENGINES:
        early, late, distance, counts = audit.match(unit, cycle, scaled, engine)
        pairs = pd.DataFrame({
            "engine": engine, "early_h5_row": early * audit.STRIDE,
            "late_h5_row": late * audit.STRIDE, "early_cycle": cycle[early],
            "late_cycle": cycle[late], "distance": distance,
        })
        uses = pairs.groupby("late_h5_row").size()
        repeated = uses[uses > 1]
        pairs["late_partner_uses"] = pairs["late_h5_row"].map(uses)
        quality.append({
            "engine": engine, **counts,
            "acceptance_pct": 100 * len(pairs) / counts["early_candidates"],
            "distance_p95": pairs["distance"].quantile(0.95),
            "unique_late": len(uses), "reused_late": len(repeated),
            "pairs_on_reused_late": int(repeated.sum()),
            "max_late_uses": int(uses.max()) if len(uses) else 0,
        })
        engine_mask = unit == engine
        ref_early = engine_mask & (cycle <= counts["early_cycle_max"])
        ref_late = engine_mask & (cycle >= counts["late_cycle_min"])
        balance.extend({"engine": engine, **row}
                       for row in matching_balance(pairs, early, late, w, ref_early, ref_late))
        sensors.extend({"engine": engine, **row}
                       for row in sensor_deltas(pairs, signals, early, late))
        pair_tables.append(pairs)

    out.mkdir(parents=True, exist_ok=True)
    sensors, balance = pd.DataFrame(sensors), pd.DataFrame(balance)
    pd.DataFrame(quality).to_csv(out / "matching_summary.csv", index=False)
    pd.concat(pair_tables, ignore_index=True).to_csv(out / "pairs.csv", index=False)
    balance.to_csv(out / "balance.csv", index=False)
    sensors.to_csv(out / "sensor_summary.csv", index=False)
    save_plots(sensors, balance, out)

    metadata = {
        "h5": str(h5_path.resolve()), "h5_bytes": h5_path.stat().st_size,
        "split": "dev", "engines": ENGINES, "sensors": SENSORS, "stride": audit.STRIDE,
        "cycle_window_fraction": audit.EDGE, "max_distance_exclusive": audit.MAX_DISTANCE,
        "matching_scale": dict(zip(audit.CONDITIONS, scale.tolist())),
        "smd": "Late minus Early mean, divided by the unweighted pooled sample "
               "standard deviation of the Early/Late candidate groups.",
        "relative_delta": "100 * (Late - Early) / Early",
        "python": sys.version.split()[0],
        "versions": {lib.__name__: lib.__version__ for lib in (h5py, np, pd, scipy, matplotlib)},
    }
    (out / "settings.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(f"Ergebnisse für {len(ENGINES)} Engines gespeichert in {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.h5, args.out)
