"""Reproduziert das Early/Late-Matching aus DS05.ipynb (Zelle 16, nullbasiert).

Dev-Split, ab Rohzeile 0 jede 100. Messung. Early/Late sind die äußeren
15 % der beobachteten Zyklusspannweite je Engine, inklusive Grenzen.
Alle Stichprobenzeilen des Dev-Splits bestimmen die Standardabweichungen
der vier Betriebsgrößen (ddof=0, Ersatz 1 bei Null). Euklidischer Abstand
nach Skalierung. Je Early-Zeile genau ein nächster Late-Kandidat laut
cKDTree, bei Gleichstand gemäß SciPy. Akzeptanz strikt unter 0.35.
Late-Kandidaten dürfen mehrfach vorkommen. Keine Zufallsauswahl.

Differenzen = Late minus Early. T30/T24 ist dimensionslos und verwendet
die positiven absoluten Sensortemperaturen direkt aus DS05. Ein Paar mit
ungültigem Verhältnis bleibt in der Balance- und Wiederverwendungsanalyse.
Alle Kennzahlen sind deskriptiv, gewichtet mit einem Beitrag pro Paar.
Für spätere Vorhersagen nur W und X_s als Merkmale verwenden. A dient zur
Zuordnung von Engine und Zyklus. Der Testsplit bleibt unangetastet.
"""

import argparse
import json
from pathlib import Path

import h5py
import matplotlib
import numpy as np
import pandas as pd
import scipy
from scipy.spatial import cKDTree

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ENGINES = (1, 5)
CONDITIONS = ("alt", "Mach", "TRA", "T2")
STRIDE, EDGE, MAX_DISTANCE = 100, 0.15, 0.35


def read_columns(h5, block, names):
    columns = [name.strip() for name in h5[f"{block}_var"].asstr()[:]]
    positions = [columns.index(name) for name in names]
    ordered = sorted(positions)
    matrix = h5[f"{block}_dev"][::STRIDE, ordered]
    return np.ascontiguousarray(matrix[:, [ordered.index(i) for i in positions]])


def match(unit, cycle, scaled, engine):
    mask = unit == engine
    if not mask.any():
        raise ValueError(f"Engine {engine} fehlt in der Dev-Stichprobe.")
    first, last = cycle[mask].min(), cycle[mask].max()
    if first == last:
        raise ValueError(f"Engine {engine} braucht mindestens zwei Flugzyklen.")
    window = EDGE * (last - first)
    early = np.flatnonzero(mask & (cycle <= first + window))
    late = np.flatnonzero(mask & (cycle >= last - window))
    distance, neighbor = cKDTree(scaled[late]).query(scaled[early], k=1)
    keep = distance < MAX_DISTANCE
    counts = {
        "first_sampled_cycle": int(first),
        "last_sampled_cycle": int(last),
        "early_cycle_max": float(first + window),
        "late_cycle_min": float(last - window),
        "early_candidates": len(early),
        "late_candidates": len(late),
        "accepted_pairs": int(keep.sum()),
        "rejected_early": int((~keep).sum()),
    }
    return early[keep], late[neighbor[keep]], distance[keep], counts


def stats(values):
    values = pd.Series(values, dtype="float64")
    valid = values[np.isfinite(values)]
    absolute = valid.abs()
    return {
        "n_pairs": len(values), "n_valid": len(valid),
        "mean": valid.mean(), "median": valid.median(),
        "p05": valid.quantile(0.05), "p95": valid.quantile(0.95),
        "median_abs": absolute.median(), "p95_abs": absolute.quantile(0.95),
        "max_abs": absolute.max(),
    }


def audit_engine(engine, unit, cycle, w, scaled, tau, folder):
    early, late, distance, counts = match(unit, cycle, scaled, engine)
    pairs = pd.DataFrame({
        "early_h5_row": early * STRIDE, "late_h5_row": late * STRIDE,
        "early_cycle": cycle[early], "late_cycle": cycle[late],
        "matching_distance": distance,
    })
    balance = []
    for j, name in enumerate(CONDITIONS):
        pairs[f"early_{name}"] = w[early, j]
        pairs[f"late_{name}"] = w[late, j]
        delta = w[late, j] - w[early, j]
        pairs[f"delta_{name}"] = delta
        balance.append({"variable": name, **stats(delta)})
    pd.DataFrame(balance).to_csv(folder / "balance.csv", index=False)

    uses = pairs.groupby("late_h5_row").size().rename("uses")
    repeated = uses.loc[uses > 1].sort_values(ascending=False, kind="stable")
    repeated.to_csv(folder / "reused_late_rows.csv")
    pairs["late_partner_uses"] = pairs["late_h5_row"].map(uses)
    counts.update({
        "unique_late_partners": len(uses),
        "late_partners_used_multiple_times": len(repeated),
        "pairs_with_reused_late_partner": int(repeated.sum()),
        "uses_beyond_first": int((repeated - 1).sum()),
        "max_uses_of_one_late_partner": int(uses.max()) if len(uses) else 0,
    })
    pd.DataFrame([counts]).to_csv(folder / "matching_summary.csv", index=False)

    pairs["tau_early"], pairs["tau_late"] = tau[early], tau[late]
    delta_tau = tau[late] - tau[early]
    pairs["delta_tau"] = delta_tau
    pairs.to_csv(folder / "pairs.csv", index=False)
    summary = stats(delta_tau)
    summary.update({
        "negative": int((delta_tau < 0).sum()),
        "zero": int((delta_tau == 0).sum()),
        "positive": int((delta_tau > 0).sum()),
    })
    pd.DataFrame([summary]).to_csv(folder / "temperature_ratio.csv", index=False)
    print(f"Engine {engine}: {len(pairs)} Paare, {len(repeated)} mehrfach genutzte "
          f"Late-Partner, Median Δ(T30/T24) = {summary['median']:.5f}")
    return delta_tau[np.isfinite(delta_tau)]


def plot_distributions(deltas, path):
    bins = np.histogram_bin_edges(np.concatenate(deltas), bins=30)
    fig, axes = plt.subplots(1, 2, sharex=True, sharey=True, figsize=(10, 4))
    for engine, ax, values in zip(ENGINES, axes, deltas):
        if values.size:
            ax.hist(values, bins=bins, weights=np.full(values.size, 100 / values.size))
        ax.axvline(0, color="black", linestyle="--", linewidth=1)
        ax.set(title=f"Engine {engine} · n = {values.size}",
               xlabel="Δ(T30/T24) · Late − Early")
    axes[0].set_ylabel("Anteil gültiger Paare (%)")
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    with h5py.File(args.h5, "r") as h5:
        unit, cycle = read_columns(h5, "A", ("unit", "cycle")).T
        w = read_columns(h5, "W", CONDITIONS)
        t24, t30 = read_columns(h5, "X_s", ("T24", "T30")).T
    if not np.isfinite(w).all() or not np.isfinite(cycle).all():
        raise ValueError("Das Matching benötigt endliche Betriebswerte und Zyklen.")
    scale = w.std(axis=0, ddof=0)
    scale[scale == 0] = 1
    scaled = w / scale
    valid = np.isfinite(t24) & np.isfinite(t30) & (t24 > 0) & (t30 > 0)
    tau = np.divide(t30, t24, out=np.full(t24.shape, np.nan), where=valid)
    tau[~np.isfinite(tau)] = np.nan

    deltas = []
    for engine in ENGINES:
        folder = args.out / f"engine_{engine}"
        folder.mkdir(parents=True, exist_ok=True)
        deltas.append(audit_engine(engine, unit, cycle, w, scaled, tau, folder))
    plot_distributions(deltas, args.out / "delta_temperature_ratio.png")
    metadata = {
        "h5": str(args.h5.resolve()), "h5_bytes": args.h5.stat().st_size,
        "split": "dev", "engines": ENGINES, "stride": STRIDE,
        "cycle_window_fraction": EDGE, "distance_strictly_below": MAX_DISTANCE,
        "dev_sample_rows": len(w), "scale": dict(zip(CONDITIONS, scale.tolist())),
        "ratio": "T30/T24", "difference": "late - early",
        "versions": {lib.__name__: lib.__version__
                     for lib in (h5py, scipy, np, pd, matplotlib)},
    }
    (args.out / "settings.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
