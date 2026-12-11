"""Generate publication-ready figures from the verified numerical tables."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BLUE, TEAL, ORANGE, GRAY = "#275f7b", "#287a72", "#ad512f", "#777883"
MAP_LABEL = {"T30_degR": "T30", "Ps30_psia": "Ps30", "Nc_rpm": "Nc",
             "Wf_lbm_s": "Wf", "HPC_shaft_power_hp": "HPC-Leistung", "HPT_power_hp": "HPT-Leistung"}


def save(fig, target, key):
    fig.savefig(target/f"{key}.pdf",bbox_inches="tight")
    fig.savefig(target/f"{key}.png",bbox_inches="tight",dpi=240)
    plt.close(fig)


def signed_responses(folder, target):
    frame = pd.read_csv(folder/"direct_and_coupled.csv").query("point=='REF' and center=='nominal'")
    columns = ["normalized_direct","normalized_mediated","normalized_closure_total"]
    fig, panels = plt.subplots(2,2,figsize=(10,6),width_ratios=[1.6,1],layout="constrained")
    handles=[]
    for i,axis in enumerate(("eff","flow")):
        x = frame.loc[frame.factor.eq(axis)].set_index("output").loc[list(MAP_LABEL),columns]
        for j,groups in enumerate((list(MAP_LABEL)[:4],list(MAP_LABEL)[4:])):
            ax = panels[i,j]
            values = -x.loc[groups]
            ticks = np.arange(len(groups))
            for k, (color, label, name) in enumerate(zip((BLUE,ORANGE,TEAL),("Direkt bei festem z","Anpassung von z","Summe"),columns)):
                h = ax.barh(ticks+(k-1)*.24,values[name],.22,color=color,label=label)
                if i==0 and j==0:
                    handles.append(h)
            ax.axvline(0,color=GRAY,lw=.8)
            ax.set(yticks=ticks,yticklabels=[MAP_LABEL[s] for s in groups],xlabel="Relative Antwort [%]")
            ax.invert_yaxis()
            ax.set_title(("Effizienzfaktor −1 %" if i==0 else "Kapazitätsfaktor −1 %") +
                         (" · Gaspfad" if j==0 else " · Welle"))
    fig.legend(handles,[h.get_label() for h in handles],loc="outside upper center", ncols=3,frameon=False)
    save(fig,target,"direct_and_coupled_ref")


def information(folder,target):
    geom = pd.read_csv(folder/"weighted_information.csv")
    comparison = geom.query("covariance=='iid_0.1' and branch=='central'").copy()
    physical = pd.read_csv(folder/"physical_separability.csv").query("branch=='central'").set_index("point")
    order = ["BODEN","START","STEIG_TIEF","STEIG_MITTEL","STEIG_TEILLAST","REISE_M07","REISE_M07_TEIL","REISE_TEILLAST","REF"]
    labels = ["Boden","Start","Steig tief","Steig mittel","Steig Teillast","Reise M0,7","Reise M0,7 Teil","Reise Teillast","REF"]
    fig,axes = plt.subplots(1,2,figsize=(11,4.6),layout="constrained")
    y = np.arange(9)
    dat = physical.loc[order]
    for axis,color,label in (("eff",BLUE,"Effizienzfaktor −1 %"),("flow",ORANGE,"Kapazitätsfaktor −1 %")):
        axes[0].plot(dat[f"Nc_change_{axis}_minus_1pct"],y,"o",color=color,label=label)
    axes[0].axvline(0,color=GRAY,lw=.8)
    axes[0].set(xlabel="Relative Nc-Änderung [%]",yticks=y,yticklabels=labels,title="Kerndrehzahl über Betriebspunkte")
    axes[0].invert_yaxis()
    axes[0].legend(frameon=False,loc="lower center",fontsize=8)
    y2 = np.arange(11)
    idx = order+["REF_x9","all_9"]
    for mode,color,marker,label in (("known",BLUE,"o","Gain bekannt"),("free_offset",ORANGE,"s","Gain frei"),
                                    ("noNc",TEAL,"x","Ohne Nc")):
        q = comparison.loc[comparison.config.eq(mode)].set_index("point").loc[idx]
        axes[1].plot(100*q.sd_flow,y2,marker,linestyle="",color=color,label=label)
    axes[1].set(xscale="log",xlabel="Lokale Flow-SD [Faktor-Prozentpunkte]",yticks=y2,
                yticklabels=labels+["9× REF","9 verschiedene"],title="Information bei 0,1 % Sensor-SD")
    axes[1].axhline(8.5,color=GRAY,lw=.7)
    axes[1].invert_yaxis()
    axes[1].legend(loc="upper left",frameon=False,fontsize=8)
    save(fig,target,"nc_and_information")


def step_check(folder,target):
    steps=pd.read_csv(folder/"step_checks.csv").query("valid and center=='nominal'")
    nominal=steps.query("step==0.001 and source=='archive'").copy()
    reduced=pd.read_csv(folder/"analytic_gate.csv").query("center=='nominal'")
    q=nominal.merge(reduced[["point","prescribed_analytic"]],on="point",validate="many_to_one")
    fig,ax=plt.subplots(figsize=(8,4.7),layout="constrained")
    for axis,color,marker,label in (("eff",BLUE,"o","Effizienzfaktor"),("flow",ORANGE,"s","Kapazitätsfaktor")):
        vals=q.loc[q.axis.eq(axis)&q.relative_sensor_gap_closed.notna()]
        ax.scatter(100*vals.relative_minus_plus_gap,100*vals.relative_sensor_gap_closed,c=color,marker=marker,label=label)
        for row in vals.loc[(~vals.prescribed_analytic)| (vals.relative_sensor_gap_closed>.1)].itertuples():
            ax.annotate(row.point,(100*row.relative_minus_plus_gap,100*row.relative_sensor_gap_closed),
                        xytext=(3,-9 if axis=="eff" else 4),textcoords="offset points",fontsize=7)
    ax.set(xlabel="Abstand der einseitigen Sensorkurven [% der zentralen Norm]",
           ylabel="Automatische vs. zentrale Sensorantwort [%]",title="Einfluss der lokalen Interpolationszelle")
    ax.legend(frameon=False)
    save(fig,target,"finite_difference_branch_check")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    args=cli.parse_args()
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"axes.grid":True,"axes.axisbelow":True,
                         "grid.alpha":.18,"font.size":9,"pdf.fonttype":42})
    folder=args.out/"figures"
    folder.mkdir(exist_ok=True)
    signed_responses(args.out,folder)
    information(args.out,folder)
    step_check(args.out,folder)
