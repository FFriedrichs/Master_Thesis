"""Generate print-ready figures from the verified Phase 5.1 numerical tables."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BLUE = "#235b77"
TEAL = "#197c71"
ORANGE = "#bb5931"
VIOLET = "#6b5790"
GRAY = "#6d7881"
STYLES = {
    "R": ("Random forest", GRAY, "s", "-"),
    "R_noNc": ("Random forest without Nc", VIOLET, "^", "--"),
    "J2": ("J2, offset fixed at zero", BLUE, "o", "-"),
    "exact_free": ("Joint inverse, free offset", ORANGE, "D", "-"),
    "exact_regularized": ("Joint inverse, shrunk offset", TEAL, "P", "-"),
}


def save(fig, out, stem):
    path = out/"figures"
    path.mkdir(exist_ok=True)
    for ext in (".pdf",".png"):
        fig.savefig(path/(stem+ext), dpi=220)
    plt.close(fig)


def performance(out, m):
    block = m.query("subset=='all' and engine=='macro' and weight in ['none','shrink']")
    fig, axs = plt.subplots(2,2,figsize=(10.9,7.1),sharex=True,layout="constrained")
    order = np.array([0,.01,.05,.1,.25,.5])
    for n,axes in zip((8,64),axs):
        for t, title,ax in zip(("eff","flow"),("Efficiency","Flow capacity"),axes):
            for method,(label,color,marker,ls) in STYLES.items():
                points = block.loc[block.budget.eq(n)&block.method.eq(method)].set_index("offset_sd_pct")
                y = points.loc[order,f"MAE_{t}"].to_numpy()*100
                ax.plot(np.arange(len(order)),y,label=label,c=color,marker=marker,ms=4.5,ls=ls,lw=1.6)
            ax.set(title=f"{title} · {n} measurements",ylabel="Engine-macro MAE (pp)")
            ax.grid(axis="y",alpha=.22)
            ax.set_xticks(np.arange(len(order)),["0","0.01","0.05","0.10","0.25","0.50"])
    axs[0,1].legend(loc="upper left",frameon=False,fontsize=8)
    axs[1,0].set_xlabel("Flight-persistent Nc offset SD (%)")
    axs[1,1].set_xlabel("Flight-persistent Nc offset SD (%)")
    save(fig,out,"ds05_offset_robustness")


def information(out, info, noise):
    select = info.query("source=='DS05' and sensor_set=='full14' and mode=='free_offset' and budget==8")
    n = noise.query("source=='pyCycle' and covariance=='iid_0.1' and design=='central' and sensor_set=='full7'")
    n = n.loc[n.point.isin(["REF","REF_x9","all_9"])]
    fig,axs=plt.subplots(1,2,figsize=(11.0,4.2),layout="constrained")
    for j,k in enumerate(("diag","shrink")):
        data=select.loc[select.covariance.eq(k)]
        for idx,(field,name) in enumerate((("eff_fraction","Efficiency"),("flow_fraction","Flow"),("min_eig_fraction","Weakest direction"))):
            values=data[field].to_numpy()*100
            x=idx+(j-.5)*.24
            axs[0].errorbar(x,np.median(values),yerr=np.abs(np.quantile(values,[.1,.9])[:,None]-np.median(values)),
                            fmt="o" if j==0 else "s",color=GRAY if j==0 else BLUE,capsize=3,
                            label=("Diagonal" if j==0 else "Correlated") if idx==0 else None)
    axs[0].set_xticks(range(3),["Efficiency","Flow","Weakest\ndirection"])
    axs[0].set(title="DS05 · Information retained with free offset",ylabel="Percentage of information with known offset",ylim=(0,105))
    axs[0].legend(frameon=False,fontsize=8)
    x=np.arange(3)
    for j,(mode,label,color) in enumerate((("known","Offset known",BLUE),("free_offset","Offset unknown",ORANGE))):
        y=n.loc[n["mode"].eq(mode)].set_index("point").loc[["REF","REF_x9","all_9"],"sd_flow"]*100
        axs[1].bar(x+(j-.5)*.25,y,width=.24,color=color,label=label)
    axs[1].set_xticks(x,["One reference","Nine repeats","Nine operating\npoints"])
    axs[1].set(title="pyCycle · Model-based uncertainty",ylabel="Local flow standard deviation (pp)")
    axs[1].legend(frameon=False,fontsize=8)
    for ax in axs: ax.grid(axis="y",alpha=.2)
    save(fig,out,"information_loss_and_operating_points")


def leakage(out, response, physical):
    ds=response.query("source=='DS05' and budget==8 and covariance=='shrink' and sensor_set=='full14' and design_variant!='nominal'")
    pp=physical.query("source=='phase1' and noise=='iid_0.1' and branch=='central' and sensor_set=='full7' and offset==0.")
    fig,ax=plt.subplots(1,2,figsize=(10.6,4.1),layout="constrained")
    modes=(("known","Known offset",BLUE),("free_offset","Free offset",ORANGE),("shrink_offset","Shrunk offset",TEAL))
    x=np.arange(2)
    for i,(mode,label,color) in enumerate(modes):
        vals=ds.loc[ds["mode"].eq(mode),["eff_to_flow","flow_to_eff"]].abs()
        center=vals.median().to_numpy()
        upper=vals.quantile(.9).to_numpy()
        ax[0].bar(x+(i-1)*.23,center,.22,color=color,label=label)
        ax[0].errorbar(x+(i-1)*.23,center,yerr=[np.zeros(2),upper-center],fmt="none",ecolor=color,capsize=3)
        p=pp.loc[pp["mode"].eq(mode)].groupby("amplitude_pct").error_flow.agg(lambda e:100*e.abs().mean())
        ax[1].bar(x+(i-1)*.23,p.loc[[1.,3.]],.22,color=color,label=label)
    ax[0].set_xticks(x,["Flow → efficiency","Efficiency → flow"])
    ax[0].set(title="DS05 · Inner engine deletion",ylabel="Absolute cross-sensitivity (scaled units)")
    ax[0].legend(frameon=False,fontsize=8)
    ax[1].set_xticks(x,["1% factor change","3% factor change"])
    ax[1].set(title="pyCycle · Controlled nonlinear responses",ylabel="Flow indicator MAE (pp)",yscale="log",ylim=(.02,30))
    for a in ax: a.grid(axis="y",alpha=.2)
    save(fig,out,"cross_sensitivity_and_finite_amplitude")


def offset_fit(out,m):
    subset=m.query("engine=='macro' and subset=='all' and weight=='shrink' and method in ['J2','exact_free','exact_regularized']")
    fig,ax=plt.subplots(1,2,figsize=(10.6,3.8),layout="constrained",sharey=True)
    for n,a in zip((8,64),ax):
        for method in ("J2","exact_free","exact_regularized"):
            label,color,marker,style=STYLES[method]
            view=subset.loc[subset.budget.eq(n)&subset.method.eq(method)].sort_values("offset_sd_pct")
            a.plot(np.arange(len(view)),view.MAE_offset*100,c=color,ls=style,marker=marker,label=label)
        a.set_xticks(range(6),["0","0.01","0.05","0.10","0.25","0.50"])
        a.set(title=f"{n} measurements",xlabel="Simulated Nc offset SD (%)",ylabel="Offset MAE (pp)")
        a.grid(axis="y",alpha=.22)
    ax[0].legend(frameon=False,fontsize=8)
    save(fig,out,"ds05_offset_recovery")


def run(out):
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"font.size":10.5,
                         "pdf.fonttype":42,"axes.titleweight":"medium"})
    m=pd.read_csv(out/"metrics_by_engine.csv",dtype={"engine":str})
    performance(out,m)
    information(out,pd.read_csv(out/"effective_information.csv"),pd.read_csv(out/"noise_amplification.csv"))
    leakage(out,pd.read_csv(out/"cross_sensitivity_analysis.csv"),pd.read_csv(out/"pycycle_nonlinear_indicator_replay.csv"))
    offset_fit(out,m)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    run(cli.parse_args().out)
