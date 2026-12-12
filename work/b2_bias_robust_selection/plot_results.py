"""Render publication-ready comparison figures from the verified output tables."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
BLUE, TEAL, ORANGE, GRAY = "#275f7b", "#287a72", "#ad512f", "#777883"
SELECTORS = ["A_S4","B_W","C_nominal","D_robust","P4_S5"]
DISPLAY = ["A · S4","B · W","C · nominell","D · robust","Phase 4 · S5"]


def save(fig,out,name):
    for extension in ("png","pdf"):
        fig.savefig(out/f"{name}.{extension}",bbox_inches="tight",dpi=240)
    plt.close(fig)


def effect(data,out):
    info=pd.read_csv(data/"paired_flight_information_error.csv").query(
        "target=='flow' and ((mode=='gain' and level_pct==.5) or mode=='missing')")
    fig,axes=plt.subplots(1,2,figsize=(10,3.8),layout="constrained")
    colors=["#326178","#66917c","#8f5877","#a16930","#388b9c","#a84f38"]
    for ax,mode,title in zip(axes,("gain","missing"),("Freier Nc-Gain · 0,5 % SD","Ohne Nc")):
        x=info.loc[info["mode"].eq(mode)]
        for (engine,block),color in zip(x.groupby("engine"),colors):
            ax.scatter(np.log2(block.Q_ratio),block.delta_abs_error_pp,s=11,alpha=.60,color=color,label=f"Engine {engine}")
        ax.axhline(0,color=GRAY,lw=.8)
        ax.axvline(0,color=GRAY,lw=.8)
        ax.set(title=title,xlabel="log₂ (schwächste Information D / A)",
               ylabel="Änderung absoluter Flow-Fehler D − A [pp]")
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,ncols=6,loc="outside upper center",frameon=False)
    save(fig,out,"information_vs_flow_error")


def profiles(data,out):
    metrics=pd.read_csv(data/"health_summary.csv").query("trial=='observed' and budget==8 and stratum=='all' and target=='flow'")
    forest=metrics.query("mode=='missing' and estimator=='R_noNc' and selector=='A_S4'").mae_pp.item()
    fig,axes=plt.subplots(1,3,figsize=(12,3.65),layout="constrained",width_ratios=(1.35,1,1))
    for selector,label,color in (("A_S4","A · S4",BLUE),("D_robust","D · robust",ORANGE)):
        for method,linestyle,cl in (("free","-","frei"),("regularized","--","regularisiert")):
            s=metrics.query("mode=='gain' and selector==@selector and estimator==@method").sort_values("level_pct")
            axes[0].plot(s.level_pct,s.mae_pp,lw=1.5,marker="o",ms=3,color=color,ls=linestyle,label=f"{label}, {cl}")
    axes[0].axhline(forest,color=TEAL,ls=":",lw=1.3,label="Historischer Forest ohne Nc")
    axes[0].legend(frameon=False,fontsize=7)
    axes[0].set(title="Auswahl und Regularisierung",xlabel="Nc-Gain-SD [%]",ylabel="Flow-MAE [pp]")
    x=np.arange(len(SELECTORS))
    for ax,mode,sd,m,title in ((axes[1],"gain",.5,"free","Gain frei · 0,5 % SD"),
                              (axes[2],"missing",0.,"J2_noNc","Nc fehlt")):
        v=metrics.query("mode==@mode and estimator==@m and level_pct==@sd").set_index("selector").loc[SELECTORS]
        ax.bar(x,v.mae_pp,color=[BLUE,GRAY,TEAL,ORANGE,"#806f94"],width=.68)
        ax.axhline(forest,color=TEAL,ls=":",lw=1.3)
        ax.set(title=title,ylabel="Flow-MAE [pp]",xticks=x,xticklabels=DISPLAY)
        ax.tick_params(axis="x",labelrotation=30)
    save(fig,out,"flow_robustness_and_baselines")


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    args=cli.parse_args()
    plt.rcParams.update({"axes.spines.right":False,"axes.spines.top":False,"pdf.fonttype":42,
                         "axes.grid":True,"grid.alpha":.18,"axes.axisbelow":True,"font.size":9})
    folder=args.out/"figures"
    folder.mkdir(exist_ok=True)
    effect(args.out,folder)
    profiles(args.out,folder)


if __name__=="__main__":
    main()
