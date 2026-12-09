"""Summarize verification runs, paired direct fits and matched multi-point contrasts."""

import argparse
from itertools import product
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from run_comparison import arrays, factor_key, inverse_methods, metrics, paired, read_archive, whiten_cells
from scenarios import CASES, CONFIG, GROUPS, HERE, Observations, PHASE1, PHASE2, POINTS, SENSORS, TAGS, whiten
from surrogates import cells_from_nodes, inverse

BLUE="#146482"
TEAL="#267768"
ORANGE="#b25d25"


def raw_fits(out):
    records={}
    for n in (1,CONFIG["draws"]):
        with np.load(out/f"monte_carlo_fits_{n}.npz",allow_pickle=False) as z:
            method_names=z["methods"]
            fits=z["factors"].astype(float)
            loss=z["chi2"].astype(float)
            for i,sid in enumerate(z["scenario_ids"]):
                records[sid]=(dict(zip(method_names,fits[i])),dict(zip(method_names,loss[i])))
    return records


def multi_table(out, grid, simulations):
    metrics_frame=pd.read_csv(out/"paired_inverse_metrics.csv")
    samples=[]
    multi=grid.query("group=='REFx3' or group=='varied3'")
    for (case,sensors,noise),rows in multi.groupby(["case","sensors","noise"],sort=False):
        design=rows.set_index("group")
        names={"REFx3","varied3"}
        if not names.issubset(design.index):
            continue
        repeats,varied=(design.loc[name] for name in ("REFx3","varied3"))
        common=dict(case=case,sensors=sensors,noise=noise,
                    d_both_eligible=bool(repeats.d_gate_eligible and varied.d_gate_eligible))
        for method in ("A","B","D"):
            if repeats.scenario_id not in simulations or varied.scenario_id not in simulations:
                samples.extend(dict(**common,method=method,target=t,n_pair=0,status="invalid_pycycle_truth")
                               for t in TAGS)
                continue
            left=simulations[repeats.scenario_id][0][method]
            right=simulations[varied.scenario_id][0][method]
            truth=np.array([repeats.truth_eff,repeats.truth_flow])
            ids=[repeats.scenario_id,varied.scenario_id]
            zeros=metrics_frame.query("scenario_id in @ids and method==@method").set_index(["group","target"])
            for p in paired({"varied3":right,"REFx3":left},truth,"varied3","REFx3"):
                t=p["target"]
                cols={f"{kind}_{m}":zeros.loc[kind,t][m] for kind in ("REFx3","varied3")
                      for m in ("mae_pp","rmse_pp","bias_pp","n_success","boundary_fraction")}
                samples.append(dict(**common,comparison=f"{p.pop('method')}-{p.pop('baseline')}",
                                    method=method,status="ok",**p,**cols))
    pd.DataFrame(samples).to_csv(out/"multipoint_comparison.csv",index=False)


def fixed_family_control(out, phase1):
    """Compare the two measurement designs with the same interpolator in both."""
    archive=read_archive(phase1)
    train=pd.read_csv(out/"surrogate_training_runs.csv")
    holdout=pd.read_csv(out/"surrogate_validation_runs.csv")
    nodes=arrays(train,archive.nominal,factor_key)
    response=arrays(holdout,archive.nominal,lambda row:row.case)
    gates=pd.read_csv(out/"surrogate_acceptance.csv").set_index(["group","method","sensors","noise"])
    groups=("REFx3","varied3")
    domains={group:list(cells_from_nodes(GROUPS[group],nodes)) for group in groups}
    rows=[]
    for labels in product(("all","no_Nc"),("iid_0.1","iid_0.5","offset"),CONFIG["inverse_cases"]):
        sensors,noise,case=labels
        truth=np.array(CASES[case])
        fit={}
        for group in groups:
            exp=Observations(group,case,sensors,noise)
            if case!="nominal" and any((point,case) not in response for point in exp.points):
                break
            native=np.zeros(21) if case=="nominal" else np.concatenate([response[point,case] for point in exp.points])
            measurement,chol,_=exp.simulate(native,CONFIG["draws"])
            fit[group]=inverse(whiten(chol,measurement.T).T,whiten_cells(domains[group],exp,chol),"triangular")[0]
        if len(fit)!=2:
            continue
        eligible=all(gates.loc[group,"triangular",sensors,noise].accepted for group in groups)
        paired_rows=paired(fit,truth,"varied3","REFx3")
        scored={group:{row["target"]:row for row in metrics(fit[group],truth,"D")} for group in groups}
        for row in paired_rows:
            target=row["target"]
            quantities={f"{group}_{metric}":scored[group][target][metric] for group in groups
                        for metric in ("mae_pp","rmse_pp","n_success")}
            rows.append(dict(case=case,sensors=sensors,noise=noise,interpolant="triangular",
                             d_both_eligible=eligible,**row,**quantities))
    pd.DataFrame(rows).to_csv(out/"multipoint_same_interpolator.csv",index=False)


def read_tables(out, prefix):
    items=sorted(out.glob(prefix+"*.csv"))
    return pd.concat([pd.read_csv(x) for x in items],ignore_index=True) if items else pd.DataFrame()


def reproduction_table(out, archive_path, phase2):
    previous=pd.read_csv(phase2/"nonlinear_pilot_solutions.csv")
    old=previous.set_index(["point","case","stage"])
    prepared=read_tables(out,"direct_reproduction_")
    if prepared.empty:
        return prepared
    archive=read_archive(archive_path)
    prepared["delta_eff_pp"]=100*(prepared.factor_eff-prepared.legacy_eff)
    prepared["delta_flow_pp"]=100*(prepared.factor_flow-prepared.legacy_flow)
    prepared["delta_chi2"]=prepared.chi2-prepared.legacy_chi2
    for row in prepared.itertuples():
        r=old.loc[row.point,row.case,row.stage]
        noise=Observations(row.point,row.case,"all",row.noise)
        chol=np.linalg.cholesky(noise.covariance())
        y=np.array([getattr(row,f"obs_{s}") for s in SENSORS])
        predicted={name:v[0] for name,v,_,_ in inverse_methods(archive,noise,chol,y[None,:]/.001)}
        for m in ("A","B"):
            archived=np.array([getattr(r,f"{m}_deg_{t}_factor") for t in TAGS])
            np.testing.assert_allclose(predicted[m],archived,atol=5e-9,rtol=0.)
    prepared.to_csv(out/"reproduction_audit.csv",index=False)
    return prepared


def pilot_summary(out, grid, simulations):
    pilot=read_tables(out,"direct_extension_")
    if pilot.empty:
        return pilot
    indexed=grid.query("sensors=='all'").set_index(["group","case","noise"])
    comparisons=[]; differences=[]; summary=[]
    for row in pilot.itertuples():
        scenario=indexed.loc[row.point,row.case,row.noise]
        truth=np.array([scenario.truth_eff,scenario.truth_flow])
        ix=int(row.draw)
        values={"C":np.array([[getattr(row,"factor_eff",np.nan),getattr(row,"factor_flow",np.nan)]])}
        if not row.success:
            values["C"][:]=np.nan
        key=dict(scenario_id=int(scenario.scenario_id),group=row.point,case=row.case,noise=row.noise,
                 draw=ix,sensors="all",d_gate_eligible=bool(scenario.d_gate_eligible),
                 interpolant=scenario.interpolant)
        if scenario.scenario_id in simulations:
            draws,cost=simulations[scenario.scenario_id]
            for m in ("A","B","D"):
                values[m]=draws[m][ix:ix+1]
                if m!="D":
                    estimates=np.array([getattr(row,f"{m}_{t}_factor") for t in TAGS])
                    np.testing.assert_allclose(values[m][0],estimates,atol=5e-8,rtol=0.)
        for method,value in values.items():
            strict=np.isfinite(value).all()
            actual_chi2=getattr(row,"chi2",np.nan) if method=="C" else cost[method][ix]
            for j,target in enumerate(TAGS):
                comparisons.append(dict(**key,method=method,target=target,
                                        true_pp=100*(truth[j]-1),estimate_pp=100*(value[0,j]-1),
                                        error_pp=100*(value[0,j]-truth[j]),chi2=actual_chi2,success=strict,
                                        seconds=getattr(row,"seconds",np.nan) if method=="C" else np.nan))
        for comparator in ("A","B","D"):
            if comparator in values:
                differences.extend(dict(**key,**x) for x in paired(values,truth,"C",comparator))
    df=pd.DataFrame(comparisons)
    for (noise,method,target),block in df.groupby(["noise","method","target"]):
        ordered=block.pivot(index="scenario_id",columns="target",values="estimate_pp")
        true=block.sort_values("scenario_id").true_pp.to_numpy()
        delta=block.sort_values("scenario_id").error_pp.to_numpy()
        # Cases have different truths. Evaluate them individually before aggregation.
        ok=np.isfinite(delta)
        d=delta[ok]
        inactive=ok & (true==0)
        nonzero=ok & (true!=0)
        box=block.sort_values("scenario_id").estimate_pp.to_numpy()
        true_peer=(grid.set_index("scenario_id").loc[ordered.index,f"truth_{'eff' if target=='flow' else 'flow'}"].to_numpy()-1)
        cross=inactive & (true_peer!=0)
        summary.append(dict(noise=noise,method=method,target=target,n_planned=len(block),n_success=len(d),
                            failure_fraction=1-ok.mean(),mae_pp=np.mean(abs(d)) if len(d) else np.nan,
                            rmse_pp=np.sqrt(np.mean(d**2)) if len(d) else np.nan,
                            bias_pp=np.mean(d) if len(d) else np.nan,
                            sd_error_pp=np.std(d,ddof=1) if len(d)>1 else np.nan,
                            q95_abs_pp=np.quantile(abs(d),.95) if len(d) else np.nan,
                            cross_target_mae_pp=np.mean(abs(delta[cross])) if cross.any() else np.nan,
                            sign_error_fraction=np.mean((box[nonzero]*true[nonzero]<-1e-4))
                            if nonzero.any() else np.nan,
                            boundary_fraction=np.mean((abs(box[ok]+4)<=.0001)|(abs(box[ok])<=.0001))
                            if ok.any() else np.nan,seconds_total=block.seconds.sum(min_count=1)))
    pd.DataFrame(comparisons).to_csv(out/"paired_direct_pilot.csv",index=False)
    pd.DataFrame(differences).to_csv(out/"paired_direct_differences.csv",index=False)
    pd.DataFrame(summary).to_csv(out/"direct_pilot_metrics.csv",index=False)
    return pilot


def plot(out):
    detail=pd.read_csv(out/"surrogate_accuracy.csv")
    result=pd.read_csv(out/"paired_inverse_metrics.csv")
    pair=pd.read_csv(out/"multipoint_comparison.csv")
    plt.rcParams.update({"axes.spines.right":False,"axes.spines.top":False,"axes.axisbelow":True,"font.size":11})
    order=list(CONFIG["held_out_factors"])
    labels=["Nur Eff.","Nur Flow","Beide","Eff. stärker","Flow stärker","Nah · beide","Nah · Eff.","Nah · Flow"]
    fig,axes=plt.subplots(1,3,figsize=(13.5,4.7),layout="constrained",sharey=True)
    for point,ax in zip(POINTS,axes):
        frame=detail.query("group==@point and noise=='iid_0.1'")
        for method,color,offset in (("bilinear",BLUE,-.16),("triangular",ORANGE,.16)):
            h=frame.query("method==@method").set_index("case")
            ax.bar(np.arange(8)+offset,h.reindex(order).whitened_rmse,width=.29,label=method,color=color)
        ax.axhline(1.,color="#555",ls="--",lw=1,label="Max. Fehlergrenze")
        ax.set(title=point,xticks=np.arange(8),xticklabels=labels,ylim=(0,None))
        ax.tick_params(axis="x",rotation=48)
        ax.grid(axis="y",alpha=.22)
    axes[0].set_ylabel("Sensor-RMSE in Standardabweichungen")
    axes[-1].legend(frameon=False,fontsize=9)
    fig.savefig(out/"vorwaertsfehler.png",dpi=165,bbox_inches="tight")
    plt.close(fig)
    subset=result.query(
        "group in @POINTS and method in ['A','B','D'] and noise in ['noise_free','iid_0.01','iid_0.1','iid_0.5']")
    fig,axes=plt.subplots(1,2,figsize=(10.9,4.5),layout="constrained",sharex=True)
    noises=["noise_free","iid_0.01","iid_0.1","iid_0.5"]
    for target,ax,title in zip(TAGS,axes,("Efficiency","Flow Capacity")):
        values=subset.query("target==@target")
        for method,color,marker in (("A",BLUE,"o"),("B",ORANGE,"s"),("D",TEAL,"D")):
            s=values.query("method==@method").groupby("noise")["mae_pp"].mean().reindex(noises)
            tag={"A":"Zentral", "B":"Einseitig", "D":"Surrogat inkl. explorativer Fits"}[method]
            ax.plot(s,color=color,marker=marker,label=tag)
        ax.set(title=title,xticks=np.arange(4),xticklabels=["Rauschfrei","0,01 %","0,1 %","0,5 %"],
               xlabel="Sensor-Standardabweichung")
        ax.grid(axis="y",alpha=.25)
    axes[0].set_ylabel("MAE über Einzelpunktfälle (pp)")
    axes[1].legend(frameon=False,fontsize=9)
    fig.savefig(out/"inverse_schaetzfehler.png",dpi=165,bbox_inches="tight")
    plt.close(fig)
    if pair.empty:
        return
    fig,axs=plt.subplots(1,2,figsize=(11,4.3),layout="constrained",sharex=True)
    conditions=[("all","iid_0.1"),("no_Nc","iid_0.1"),("all","offset"),("no_Nc","offset")]
    tx=["Vollständig","Ohne Nc","Vollständig + Offset","Ohne Nc + Offset"]
    for target,ax,title in zip(TAGS,axs,("Efficiency","Flow Capacity")):
        for i,(method,color) in enumerate((("B",ORANGE),("D",TEAL))):
            values=[]
            for sensor,no in conditions:
                p=pair.query("sensors==@sensor and noise==@no and method==@method and target==@target")
                values.append(p.mean_delta_abs_pp.mean())
            ax.bar(np.arange(4)+(i-.5)*.32,values,width=.30,label=method,color=color)
        ax.set(title=title,xticks=np.arange(4),xticklabels=tx)
        ax.tick_params(axis="x",rotation=25)
        ax.axhline(0,color="#555",lw=.8)
        ax.grid(axis="y",alpha=.22)
    axs[0].set_ylabel("MAE-Differenz · drei Punkte minus 3× REF (pp)")
    axs[1].legend(frameon=False)
    fig.suptitle("Mehrpunktvergleich bei 0,1 % Sensor-Standardabweichung",fontsize=13)
    fig.savefig(out/"mehrpunktvergleich.png",dpi=165,bbox_inches="tight")
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=HERE)
    parser.add_argument("--archive",type=Path,default=PHASE1)
    parser.add_argument("--phase2",type=Path,default=PHASE2)
    args=parser.parse_args()
    index=pd.read_csv(args.out/"monte_carlo_scenarios.csv")
    data=raw_fits(args.out)
    multi_table(args.out,index,data)
    fixed_family_control(args.out,args.archive)
    previous=reproduction_table(args.out,args.archive,args.phase2)
    direct=pilot_summary(args.out,index,data)
    batch=pd.read_csv(args.out/"batch_optimization_diagnostics.csv").assign(kind="monte_carlo_or_noise_free")
    pd.concat([batch,previous,direct],ignore_index=True).to_csv(args.out/"optimization_diagnostics.csv",index=False)
    plot(args.out)


if __name__=="__main__":
    main()
