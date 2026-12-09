"""Generate tables and figures from valid HBTF operating-point solutions."""
import argparse
from itertools import combinations
from pathlib import Path
import json

import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np

from run_operating_identifiability import (
    BASE, POINTS, SIGNALS, STEPS, jacobian, measures, persist, read_csv, signal_vector
)

LABELS = [s.split("_", 1)[0] for s in SIGNALS]
COLORS = {"eff": "#22658d", "flow": "#ae5d31", "both": "#5e5a80"}
SCHEMES = ("central", "minus", "plus")


def combine(out):
    gate = json.loads((out/"stability_gate.json").read_text())
    reference = read_csv(out/"reference_runs.csv")
    files = [out/f"point_runs_{s}.csv" for s in ("A","B")]
    if gate["central_step_stable"] and not all(f.exists() for f in files):
        raise RuntimeError("Both operating-point batches must be complete.")
    rows = reference + [r for f in files if f.exists() for r in read_csv(f)]
    persist(out/"simulation_runs.csv", rows)
    return gate, rows, reference


def fit_per_point(rows, h):
    design = []
    metrics = []
    j_rows = []
    matrices = {}
    linearization = []
    for key, point in POINTS.items():
        subset = [r for r in rows if r["point"]==key]
        nominal = [r for r in subset if r["phase"]=="nominal"]
        if len(nominal)>1:
            raise ValueError(f"Duplicated selected nominal for {key}")
        row = dict(point=key, altitude_ft=point.altitude_ft, mach=point.mach, t4_command_degR=point.t4_degR,
                   dT_ISA_degR=0, mode="T4_Balance", rationale=point.rationale,
                   planned=True, nominal_attempted=bool(nominal), n_attempts=len(subset))
        if not nominal:
            design.append(dict(row, nominal_valid=False, status="not_run"))
            continue
        base = nominal[0]
        if base["valid"]!="True":
            design.append(dict(row, nominal_valid=False, status="nominal_failed", error=base["error"]))
            continue
        n = signal_vector(base)
        base_physics = {f"nominal_{k}":float(base[k]) for k in (
            "Fn_lbf", "Nc_rpm", "T24_degR", "P24_psia", "Ps30_psia", "HPC_shaft_power_hp",
            "hpc_NcMap", "hpc_RlineMap", "HPC_stall_margin_SMN_pct", "OD_full_pwr_residual_norm")}
        od_steps = [r for r in subset if r["phase"]=="step"]
        jac = jacobian(od_steps,base,h)
        if jac is None:
            design.append(dict(row, **base_physics, nominal_valid=True, status="central_difference_failed"))
            continue
        design.append(dict(row, **base_physics, nominal_valid=True, status="valid"))
        central = jac["central"]
        matrices[key] = central
        asym = np.linalg.norm(jac["plus"]-jac["minus"],axis=0)/np.linalg.norm(central,axis=0)
        metrics.append(dict(point=key, step=h, **measures(central), asym_eff=asym[0], asym_flow=asym[1]))
        for i,k in enumerate(SIGNALS):
            j_rows.append(dict(point=key, sensor=k, nominal=n[i], step=h,
                               **{f"{mode}_{axis}": jac[mode][i,j] for mode in SCHEMES
                                  for j,axis in enumerate(("eff","flow"))}))
        point_cases = {}
        for result in subset:
            if result["valid"]!="True" or (result["phase"]!="degradation" and not (
                key=="REF" and result["phase"]=="step" and result["direction"]=="-1"
                and float(result["step"])==.01
            )):
                continue
            e,w = (float(result[s])-1. for s in ("factor_eff","factor_flow"))
            size = max(abs(e),abs(w))
            kind = "both" if e and w else ("eff" if e else "flow")
            actual = (signal_vector(result)-n)/abs(n)
            factor_change = np.array([e,w])
            prediction = central @ factor_change
            negative_prediction = jac["minus"] @ factor_change
            pct = round(100*size,9)
            point_cases[(pct,kind)] = (actual,dict(point=key, kind=kind, reduction_pct=pct,
                                      normalized_actual_norm=np.linalg.norm(actual),
                                      normalized_predicted_norm=np.linalg.norm(prediction),
                                      relative_error_pct=100*np.linalg.norm(actual-prediction)/np.linalg.norm(actual),
                                      relative_error_minus_pct=100*np.linalg.norm(actual-negative_prediction)/np.linalg.norm(actual),
                                      delta_Fn_lbf=float(result["Fn_lbf"])-float(base["Fn_lbf"]),
                                      delta_hpc_Wc_lbm_s=float(result["hpc_Wc_lbm_s"])-float(base["hpc_Wc_lbm_s"]),
                                      delta_HPC_shaft_power_hp=float(result["HPC_shaft_power_hp"])-float(base["HPC_shaft_power_hp"]),
                                      delta_hpc_eff=float(result["hpc_eff"])-float(base["hpc_eff"]),
                                      delta_hpc_PR=float(result["hpc_PR"])-float(base["hpc_PR"]),
                                      delta_hpc_RlineMap=float(result["hpc_RlineMap"])-float(base["hpc_RlineMap"]),
                                      delta_hpc_NcMap=float(result["hpc_NcMap"])-float(base["hpc_NcMap"]),
                                      **dict(zip(SIGNALS, 100*actual))))
        for (pct, kind), (actual, record) in point_cases.items():
            if kind=="both" and all((pct,t) in point_cases for t in ("eff","flow")):
                sum_of_single_effects = sum(point_cases[(pct,t)][0] for t in ("eff","flow"))
                record["nonadditivity_pct"] = 100*np.linalg.norm(actual-sum_of_single_effects)/np.linalg.norm(actual)
            linearization.append(record)
    return design, metrics, j_rows, matrices, linearization


def ablation_and_stacking(matrices):
    if not matrices:
        return [], []
    names = list(matrices)
    stack = np.stack([matrices[k] for k in names])
    full = stack.reshape((-1,2))
    stacked = [dict(points=" + ".join(names), count=len(names), **measures(full),
                    sigma_min_per_sqrt_point=measures(full)["sigma_min"]/np.sqrt(len(names)))]
    for a,b in combinations(names,2):
        j = np.vstack([matrices[a], matrices[b]])
        m = measures(j)
        stacked.append(dict(points=f"{a} + {b}", count=2, **m,
                            sigma_min_per_sqrt_point=m["sigma_min"]/np.sqrt(2)))
    omitted = []
    for key, group in [(k, stack[i:i+1]) for i,k in enumerate(names)] + [("all_stacked",stack)]:
        m = measures(group.reshape((-1,2)))
        for i,k in enumerate(SIGNALS):
            reduced = np.delete(group,i,axis=1).reshape((-1,2))
            new = measures(reduced)
            if new["sigma_min"] > m["sigma_min"] + 1e-12:
                raise ValueError("Dropping a row cannot increase the unweighted sigma_min.")
            omitted.append(dict(point=key, removed_sensor=k, **new,
                                delta_condition=new["condition_2"]-m["condition_2"],
                                sigma_min_retained_pct=100*new["sigma_min"]/m["sigma_min"]))
    return omitted, stacked


def map_transition(rows, axes):
    nominal = rows[0]
    records = []
    for h in STEPS:
        for target in ("eff","flow"):
            pair = [r for r in rows if r["phase"]=="step" and float(r["step"])==h and r["axis"]==target]
            if len(pair)!=2 or not all(r["valid"]=="True" for r in pair):
                continue
            negative, positive = sorted(pair, key=lambda x:int(x["direction"]))
            for coord, grid in axes.items():
                lo, x, hi = (float(r[coord]) for r in (negative,nominal,positive))
                crossed = [g for g in grid if min(lo,hi)+1e-9<g<max(lo,hi)-1e-9]
                if max(abs(x-lo),abs(x-hi))>1e-10:
                    records.append(dict(step=h, target=target, coordinate=coord, minus=lo, nominal=x, plus=hi,
                                        traversed_interior_knots=" ".join(map(str,crossed)),
                                        nominal_at_knot=nominal[f"{coord}_at_knot"]))
    return records


def write_if_any(out, name, rows, fields=()):
    if rows:
        persist(out/name, rows)
    elif fields:
        (out/name).write_text(",".join(fields)+"\n", encoding="utf-8")


def heatmap(out, metric_rows, cases, key):
    names = [r["point"] for r in metric_rows]
    if not names:
        return
    by_case = {(r["point"],r["reduction_pct"]):[r[s] for s in SIGNALS] for r in cases if r["kind"]==key}
    mats = [np.array([by_case.get((name,k), [np.nan]*len(SIGNALS)) for name in names])
            for k in (1.,3.)]
    magnitude = max(float(np.nanmax(np.abs(m))) if np.isfinite(m).any() else 0. for m in mats)
    if magnitude == 0:
        return
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#e4e9ec")
    fig, axs = plt.subplots(1,2,figsize=(11.8,max(4.5,.4*len(names)+2.5)),layout="constrained",sharey=True)
    for ax,k,m in zip(axs,(1,3),mats):
        heat = ax.imshow(m,cmap=cmap,norm=TwoSlopeNorm(vmin=-magnitude,vcenter=0,vmax=magnitude),aspect="auto")
        for (i,j),v in np.ndenumerate(m):
            label = f"{v:+.2f}".replace(".",",") if np.isfinite(v) else "–"
            ax.text(j,i,label,ha="center",va="center",fontsize=8,
                    color="white" if np.isfinite(v) and abs(v)>.64*magnitude else "#1c2831")
        ax.set(title=f"−{k} % Kennfeldfaktor",xticks=range(len(SIGNALS)),xticklabels=LABELS,
               yticks=range(len(names)),yticklabels=names,xlabel="DS05-Sensoranalog")
    fig.suptitle("Efficiency" if key=="eff" else "Flow Capacity",fontsize=15)
    fig.colorbar(heat,ax=axs,label="Simulierte Änderung zum lokalen Nominalwert (%)",shrink=.82)
    fig.savefig(out/f"{key}_sensor_heatmap.png",dpi=180)
    plt.close(fig)


def point_figure(out, metrics):
    if not metrics:
        return
    names = [r["point"] for r in metrics]
    fig, axs = plt.subplots(1,2,figsize=(10,4.7),layout="constrained",sharey=True)
    for ax,k,label in zip(axs,("condition_2","sigma_min"),("Konditionszahl κ₂","Kleinster Singulärwert σ₂")):
        values = [r[k] for r in metrics]
        b = ax.barh(names,values,color="#22658d",height=.6)
        ax.margins(x=.18)
        ax.bar_label(b,fmt="%.3g",padding=3,fontsize=8)
        ax.set(xlabel=label)
        ax.grid(axis="x",alpha=.22)
    axs[0].invert_yaxis()
    fig.savefig(out/"conditioning_by_operating_point.png",dpi=180)
    plt.close(fig)


def step_figure(out):
    rows = read_csv(out/"jacobian_step_convergence.csv")
    fig, axs = plt.subplots(2,2,figsize=(9,6.1),layout="constrained",sharex=True)
    for mode,color in zip(SCHEMES,("#22658d","#ac5a39","#3e7e62")):
        sub = [r for r in rows if r["kind"]=="standard" and r["scheme"]==mode and r["valid"]=="True"]
        for ax,k,label in zip(axs.flat,("sigma_max","sigma_min","condition_2","cosine"),
                              ("Größter Singulärwert σ₁","Kleinster Singulärwert σ₂","Konditionszahl κ₂","Kosinusähnlichkeit")):
            ax.plot([100*float(r["step"]) for r in sub],[float(r[k]) for r in sub],marker="o",color=color,
                    label={"central":"Zentral", "minus":"Einseitig −", "plus":"Einseitig +"}[mode])
            ax.set(xscale="log",ylabel=label,xticks=[100*h for h in STEPS],xticklabels=["0,1","0,25","0,5","1"])
            ax.minorticks_off()
            ax.grid(alpha=.22)
    handles,labels=axs[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="outside upper center",ncol=3,frameon=False)
    fig.supxlabel("Symmetrische Faktoränderung (%)")
    fig.savefig(out/"finite_difference_steps.png",dpi=180)
    plt.close(fig)


def nc_figure(out, metrics, cases):
    names = [r["point"] for r in metrics]
    if not names:
        return
    fig, axs = plt.subplots(1,2,figsize=(11,4.9),sharey=True,layout="constrained")
    for ax,k in zip(axs,(1,3)):
        for t,offset in (("eff",-.14),("flow",.14)):
            n = {r["point"]:r["Nc_rpm"] for r in cases if r["kind"]==t and r["reduction_pct"]==k}
            v = [n.get(key,np.nan) for key in names]
            ax.barh(np.arange(len(names))+offset,v,height=.26,label={"eff":"Efficiency","flow":"Flow Capacity"}[t],
                    color=COLORS[t])
        ax.axvline(0,color="#22343f",lw=.8)
        ax.set(title=f"−{k} % Kennfeldfaktor",xlabel="Simulierte Änderung von Nc (%)",yticks=range(len(names)),
               yticklabels=names)
        ax.grid(axis="x",alpha=.22)
    axs[0].invert_yaxis()
    handles,labels=axs[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="outside upper center",ncol=2,frameon=False)
    fig.savefig(out/"nc_by_operating_point.png",dpi=180)
    plt.close(fig)


def run(out):
    gate,rows,reference = combine(out)
    step_figure(out)
    axes = json.loads((out/"map_axes.json").read_text())
    write_if_any(out,"map_transition_diagnostics.csv",map_transition(reference,axes))
    design,metric,j,matrices,errors = fit_per_point(rows,gate["selected_step"])
    ablation,stacked = ablation_and_stacking(matrices)
    for name, result, fields in (
        ("operating_points.csv",design,()),
        ("jacobian_by_operating_point.csv",j,("point","sensor")),
        ("identifiability_metrics.csv",metric,("point","sigma_max","sigma_min","condition_2")),
        ("sensor_ablation.csv",ablation,("point","removed_sensor","sigma_min_retained_pct")),
        ("stacked_identifiability.csv",stacked,("points","count","sigma_min","condition_2")),
        ("linearization_errors.csv",errors,("point","kind","reduction_pct","relative_error_pct")),
    ):
        write_if_any(out,name,result,fields)
    heatmap(out,metric,errors,"eff")
    heatmap(out,metric,errors,"flow")
    point_figure(out,metric)
    nc_figure(out,metric,errors)
    print(f"{len(design)} planned conditions, {len(metric)} usable Jacobians, {len(errors)} valid empirical comparisons")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=Path(__file__).resolve().parent)
    args = cli.parse_args()
    run(args.out.resolve())
