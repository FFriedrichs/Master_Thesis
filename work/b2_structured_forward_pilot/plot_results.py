"""Generate reproducible figures for the forward checks and inverse comparisons."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BLUE = "#245d77"
TEAL = "#187863"
ORANGE = "#bb5931"
VIOLET = "#6b5790"
GRAY = "#65717c"
METHODS = {
    "R":("Random forest", GRAY, "s", "-"),
    "R_noNc":("Random forest without Nc",VIOLET,"^","--"),
    "J2":("J2 · Ridge, zero offset",BLUE,"o","-"),
    "Ridge_gain_free":("Ridge · free offset","#7c5039","v",":"),
    "NN_zero":("Neural · zero offset",TEAL,"P","-"),
    "NN_gain_free":("Neural · free offset",ORANGE,"D","-"),
    "NN_gain_regularized":("Neural · regularized offset","#3a929c","X","--"),
}


def save(fig,out,name):
    folder=out/"figures"
    folder.mkdir(exist_ok=True)
    for ext in (".pdf",".png"):
        fig.savefig(folder/f"{name}{ext}",dpi=200)
    plt.close(fig)


def forwards(out,fw,gate):
    fig,axes=plt.subplots(1,2,figsize=(10.8,4.0),layout="constrained")
    eng=np.arange(1,7)
    a=fw.query("role=='outer' and subset=='all' and offset_sd_pct==0 and budget==8")
    a=a.pivot(index="outer_engine",columns="model",values="rmse")
    for j,(tag,color) in enumerate((("Ridge",BLUE),("Structured",TEAL))):
        axes[0].bar(eng+(j-.5)*.24,a.loc[eng,tag],.23,label=tag,color=color)
    axes[0].set(title="Held-out engine · eight S4 points",ylabel="Forward sensor RMSE (normalized)",
                xlabel="Outer engine",xticks=eng)
    axes[0].legend(frameon=False,fontsize=8)
    for n,label,color in ((8,"Eight points",BLUE),(64,"64 points",TEAL)):
        block=gate.loc[gate.budget.eq(n)].set_index("engine").loc[eng]
        axes[1].plot(eng,100*block.stable_fraction,c=color,marker="o",label=label)
        axes[1].plot(eng,100*block.stable_projected_fraction,c=color,marker="x",ls="--",alpha=.7)
    axes[1].axhline(80,c=GRAY,ls=":",label="Gate threshold")
    axes[1].set(title="Training-only inner engine deletion",ylabel="Stable health response axes (%)",
                xlabel="Outer engine omitted from training",xticks=eng,ylim=(50,104))
    axes[1].legend(frameon=False,fontsize=8)
    axes[1].text(.02,.05,"Dashed: after projecting out Nc offset",transform=axes[1].transAxes,fontsize=8)
    for a in axes:a.grid(axis="y",alpha=.2)
    save(fig,out,"forward_accuracy_and_stability")


def health(out,metrics):
    df=metrics.query("subset=='all' and engine=='macro'")
    fig,axes=plt.subplots(2,2,figsize=(10.8,7.0),sharex=True,layout="constrained")
    for n,axes_row in zip((8,64),axes):
        for ax,t,title in zip(axes_row,("eff","flow"),("Efficiency","Flow capacity")):
            for tag,(label,color,mark,ls) in METHODS.items():
                a=df.loc[df.method.eq(tag)&df.budget.eq(n)].sort_values("offset_sd_pct")
                if not a.empty:
                    ax.plot(a.offset_sd_pct,a[f"MAE_{t}"]*100,label=label,c=color,marker=mark,ls=ls,ms=4.5)
            ax.grid(axis="y",alpha=.22)
            ax.set(title=f"{title} · {n} measurements",ylabel="Engine-macro MAE (pp)")
    for ax in axes[1]:
        ax.set_xlabel("Relative persistent Nc offset SD (%)")
        ax.set_xticks([0.,.05,.1,.25,.5],["0","0.05","0.10","0.25","0.50"])
    axes[0,1].legend(loc="upper left",frameon=False,fontsize=7.6,ncols=1)
    save(fig,out,"health_errors_under_nc_offset")


def fallback(out,metrics):
    block=metrics.query("engine=='macro' and subset=='all'")
    fig,axes=plt.subplots(1,2,figsize=(10.8,3.8),layout="constrained")
    for j,(method,label,color) in enumerate((("J2_fallback","J2 + fallback",BLUE),("NN_fallback","Neural + fallback",TEAL))):
        for n,ls in ((8,"-"),(64,"--")):
            val=block.query("method==@method and budget==@n").sort_values("offset_sd_pct")
            if val.empty:
                continue
            primary={"J2_fallback":"J2","NN_fallback":"NN_zero"}[method]
            base=block.query("method==@primary and budget==@n").sort_values("offset_sd_pct")
            if j==0:
                axes[0].plot(val.offset_sd_pct,100*val.fallback_fraction,label=f"{n} points",c=BLUE if n==8 else VIOLET,
                             ls=ls,marker="o",ms=4)
            axes[1].plot(val.offset_sd_pct,100*(val.MAE_flow.to_numpy()-base.MAE_flow.to_numpy()),
                         c=color,ls=ls,label=f"{label}, {n} points",marker="o",ms=4)
    for ax in axes:
        ax.set_xlabel("Relative persistent Nc offset SD (%)")
        ax.grid(axis="y",alpha=.22)
        ax.legend(frameon=False,fontsize=8)
    axes[0].set(title="Inference-time switch to no-Nc forest",ylabel="Flights switched (%)")
    axes[1].set(title="Effect on flow estimation",ylabel="Flow MAE change vs primary (pp)")
    axes[1].axhline(0,color=GRAY,lw=.7)
    save(fig,out,"fallback_tradeoff")


def run(out):
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"font.size":10.2,"pdf.fonttype":42})
    a=pd.read_csv(out/"forward_summary.csv")
    b=pd.read_csv(out/"gate_by_fold.csv")
    c=pd.read_csv(out/"metrics_by_engine.csv",dtype={"engine":str})
    forwards(out,a,b)
    health(out,c)
    fallback(out,c)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    run(cli.parse_args().out)
