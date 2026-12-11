"""Generate German vector figures and 240 dpi PNGs from the numerical tables."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BLUE, TEAL, ORANGE = "#225773", "#1a807c", "#b2532d"


def save(fig, path):
    fig.savefig(path.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(path.with_suffix(".png"), bbox_inches="tight", dpi=240)
    plt.close(fig)


def inverse_panel(out, plots):
    results = pd.read_csv(out / "inverse_summary.csv").query("group=='all' and budget==8")
    info = pd.read_csv(out / "geometry_summary.csv").query("budget==8 and drop_Nc=='no' and mode=='free_offset'")
    fig, axes = plt.subplots(1, 3, figsize=(12.1, 3.35), layout="constrained")
    regimes = [("Sauber, Offset fest 0", "no", "zero", 0., BLUE, "o"),
               ("0,5 % Nc-Offset-SD, Offset frei", "no", "free", .5, ORANGE, "s"),
               ("Ohne Nc", "yes", "zero", 0., TEAL, "^")]
    for ax, axis, name in zip(axes, ("eff", "flow", ""), ("HPC Efficiency", "HPC Flow Capacity", "")):
        if not axis:
            break
        for label, drop, inv, sd, color, marker in regimes:
            q = results.query("target==@axis and drop_Nc==@drop and inversion==@inv and offset_sd_pct==@sd")
            ax.plot(q.variant, q.mae_pp, marker=marker, color=color, label=label, linewidth=1.5)
        ax.set(title=name, ylabel="Flug-MAE [pp]", xlabel="Sensorvariante")
        ax.grid(axis="y", alpha=.2)
    handles, legend_labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="outside upper center", ncols=3, frameon=False, fontsize=9)
    axes[2].plot(info.variant, info.lambda_min_ratio_to_A, marker="o", color=TEAL, linewidth=1.5)
    axes[2].axhline(1, linestyle="--", color=BLUE, linewidth=1.2)
    axes[2].set(title="Schwächste Health-Richtung", ylabel="Median λmin relativ zu A", xlabel="Sensorvariante",
                ylim=(.75, 1.33))
    axes[2].grid(axis="y", alpha=.2)
    save(fig, plots / "oracle_flow_information")


def proxy_panel(out, plots):
    data = pd.read_csv(out / "state_health_correlations.csv").query("group in ['raw_64','W_adjusted_64']")
    labels = {"delta_T_K": "Temperaturhub", "eta_is": "η isentropisch (Proxy)", "pressure_ratio": "Druckverhältnis (Proxy)",
              "W25_corr_kg_s": "Korrigierter Massenstrom", "Nc_corr_rpm": "Korrigierte Drehzahl",
              "HPC_power_MW": "HPC-Leistung (Proxy)"}
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4), layout="constrained", sharey=True)
    locs = np.arange(len(labels))
    for ax, group, title in zip(axes, ("raw_64", "W_adjusted_64"), ("Ohne W-Bereinigung", "Nach W-Bereinigung")):
        subset = data.query("group==@group")
        for axis, offset, color in (("eff", -.13, BLUE), ("flow", .13, ORANGE)):
            stats = subset.query("target==@axis").groupby("proxy").rho.agg(["median", "min", "max"]).loc[list(labels)]
            ax.errorbar(stats["median"], locs+offset,
                        xerr=[stats["median"]-stats["min"], stats["max"]-stats["median"]],
                        color=color, fmt="o", capsize=3, label="Efficiency" if axis=="eff" else "Flow")
        ax.axvline(0, color="#666666", linewidth=.7)
        ax.set(title=title, xlabel="Spearman ρ über Flüge", xlim=(-1.05, 1.05), yticks=locs, yticklabels=list(labels.values()))
        ax.grid(axis="x", alpha=.18)
    axes[0].invert_yaxis()
    axes[0].legend(frameon=False, loc="upper right", fontsize=8)
    save(fig, plots / "intermediate_associations")


def controlled_panel(out, plots):
    source = pd.read_csv(out / "pycycle_controlled_changes.csv").query("source=='phase52a'")
    labels = dict(hpc_eff="η HPC", hpc_Wc_lbm_s="Korrigierter Massenstrom",
                  hpc_W_in_lbm_s="Tatsächlicher Massenstrom", hpc_PR="HPC-Druckverhältnis",
                  HPC_shaft_power_hp="HPC-Wellenleistung", HPT_power_hp="HPT-Leistung", Nc_rpm="Kerndrehzahl")
    case = [("eff_only", "Effizienzfaktor −1 %", BLUE), ("flow_only", "Kapazitätsfaktor −1 %", ORANGE),
            ("combined", "Beide −1 %", TEAL)]
    wide = source.pivot(index="output", columns="kind", values="relative_pct").loc[list(labels)]
    fig, ax = plt.subplots(figsize=(8, 4), layout="constrained")
    locations = np.arange(len(labels))
    for i, (name, title, color) in enumerate(case):
        ax.barh(locations+(i-1)*.24, wide[name], height=.23, color=color, label=title)
    ax.set(yticks=locations, yticklabels=list(labels.values()), xlabel="Relative Änderung zum nominalen REF-Punkt [%]")
    ax.axvline(0, color="#666666", linewidth=.7)
    ax.grid(axis="x", alpha=.2)
    ax.invert_yaxis()
    ax.legend(loc="upper left", bbox_to_anchor=(0, 1.14), ncol=3, frameon=False, fontsize=8)
    save(fig, plots / "pycycle_hpt_hpc_responses")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE)
    args = cli.parse_args()
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False,
                         "axes.labelsize": 9, "axes.titlesize": 11, "pdf.fonttype": 42})
    target = args.out / "figures"
    target.mkdir(exist_ok=True)
    inverse_panel(args.out, target)
    proxy_panel(args.out, target)
    controlled_panel(args.out, target)
