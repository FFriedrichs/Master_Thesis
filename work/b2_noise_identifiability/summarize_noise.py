"""Generate presentation figures and summaries from the stored B2 results."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np
import pandas as pd

from study_noise import HERE, NOISE_LEVELS_PCT, metrics

BLUE, ORANGE, TEAL, RED = "#146887", "#b35b2b", "#238677", "#a04150"
MARKS = {"A_free": (BLUE, "o"), "A_deg": (ORANGE, "s"),
         "B_deg": (TEAL, "^"), "B_signed": (RED, "D")}
POINT_LABELS = {"REF":"Ref.", "BODEN":"Bodennah", "START":"Start",
                "STEIG_TIEF":"Steig tief", "STEIG_MITTEL":"Steig mittel",
                "STEIG_TEILLAST":"Steig Teillast", "REISE_M07":"Reise M 0,7",
                "REISE_TEILLAST":"Reise Teillast", "REISE_M07_TEIL":"Reise M 0,7 Teill."}
NOISE_LABELS = {"iid_0.1": "Unabhängig", "persistent_0.1": "Zusätzlich Offset 0,1 %",
                "persistent_0.25": "Zusätzlich Offset 0,25 %"}


def setup():
    plt.rcParams.update({"font.size":11, "axes.spines.right":False, "axes.spines.top":False,
                         "legend.frameon":False, "axes.axisbelow":True, "figure.dpi":125})


def save(fig, out, filename):
    fig.savefig(out/filename, dpi=165, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def uncertainty(out, u):
    ids = [f"iid_{v:g}" for v in NOISE_LEVELS_PCT]
    tab = u.query("noise in @ids and branch=='central'")
    fig, axes = plt.subplots(1,2,figsize=(11,4.4),layout="constrained",sharex=True)
    for t, name, ax in zip(("eff","flow"),("Efficiency","Flow Capacity"),axes):
        field = f"sd_{t}_pp"
        low = tab.groupby("noise")[field].min().reindex(ids)
        high = tab.groupby("noise")[field].max().reindex(ids)
        ref = tab.query("point=='REF'").set_index("noise")[field].reindex(ids)
        ax.fill_between(NOISE_LEVELS_PCT,low,high,color=BLUE,alpha=.19,label="Spanne über neun Punkte")
        ax.plot(NOISE_LEVELS_PCT,ref,color=BLUE,marker="o",label="Referenz")
        ax.set(xscale="log",yscale="log", title=name, xlabel="Sensor-Standardabweichung (%)",
               xticks=NOISE_LEVELS_PCT, xticklabels=["0,01","0,05","0,1","0,25","0,5","1"])
        ax.grid(True,which="major",alpha=.22)
    axes[0].set_ylabel("Parameter-Standardabweichung (pp)")
    axes[1].legend(loc="upper left")
    save(fig,out,"parameter_noise.png")


def nc(out, abl, multi):
    plot = abl.query("noise.str.startswith('nc_') and dropped=='none'",engine="python").copy()
    plot["nc_pct"] = plot.noise.str.slice(3).astype(float)
    fig, axes = plt.subplots(1,2,figsize=(11,4.4),layout="constrained",sharex=True)
    for point, color in zip(("REF","BODEN","REISE_M07"),(BLUE,ORANGE,TEAL)):
        frame=plot.query("point==@point").sort_values("nc_pct")
        cap=multi.query("group==@point and noise=='iid_0.1' and sensors=='no_Nc'").iloc[0]
        for ax, target, label in zip(axes,("eff","flow"),("Efficiency","Flow Capacity")):
            field=f"sd_{target}_pp"
            ax.plot(frame.nc_pct,frame[field],color=color,marker="o",markersize=4,label=POINT_LABELS[point])
            ax.axhline(cap[field],ls=":",color=color,alpha=.55)
            ax.set(xscale="log",yscale="log",title=label,xlabel="Nc-Standardabweichung (%)")
            ax.grid(True,alpha=.22)
    axes[0].set_ylabel("Parameter-Standardabweichung (pp)")
    axes[1].legend(loc="upper left")
    fig.suptitle("Nc-Unsicherheit bei 0,1 % für alle übrigen Sensoren · gepunktet ohne Nc",fontsize=13)
    save(fig,out,"nc_sensitivity.png")


def ellipse(ax, row, label, color):
    patch = Ellipse((0,0), 2*row.joint95_major_pp, 2*row.joint95_minor_pp,
                    angle=row.joint95_angle_deg,facecolor=color,edgecolor=color,alpha=.18,lw=2.0)
    ax.add_patch(patch)
    ax.add_patch(Ellipse((0,0),2*row.joint95_major_pp,2*row.joint95_minor_pp,
                         angle=row.joint95_angle_deg, fill=False,color=color,lw=1.5,label=label))


def ellipses(out,u,m):
    fig, (a,b) = plt.subplots(1,2,figsize=(11,4.6),layout="constrained")
    ref = u.query("point=='REF' and noise=='iid_0.1'")
    for branch,name,color in (("central","Zentral",BLUE),("minus","Einseitig −",ORANGE),("plus","Einseitig +",TEAL)):
        ellipse(a,ref.query("branch==@branch").iloc[0],name,color)
    for group,n,name,color in (("REF","iid_0.1","1× REF",BLUE),("all9","iid_0.1","Neun Punkte",TEAL),
                               ("all9","persistent_0.1","Neun Punkte + Offset",ORANGE)):
        row=m.query("group==@group and noise==@n and sensors=='no_Nc'").iloc[0]
        ellipse(b,row,name,color)
    for ax, title, ymax, xmax in ((a,"Referenz mit sieben Sensoren",1.14,.36),(b,"Ohne Nc",10.9,2.4)):
        ax.set(xlim=(-xmax,xmax),ylim=(-ymax,ymax),title=title,xlabel="Efficiency-Schätzfehler (pp)")
        ax.axhline(0,color="gray",alpha=.23)
        ax.axvline(0,color="gray",alpha=.23)
        ax.legend(loc="upper right",fontsize=9)
    a.set_ylabel("Flow-Schätzfehler (pp)")
    fig.suptitle("Gemeinsame theoretische 95-%-Ellipsen · Achsenskalierung je Teilbild",fontsize=13)
    save(fig,out,"uncertainty_ellipses.png")


def multipoint(out,m):
    order = ["REFx2","REF+REISE_M07","BODEN+REISE_M07","REFx9","REISE_M07x9","all9"]
    labels = ["2× REF","REF + M 0,7","Boden + M 0,7","9× REF","9× M 0,7","Neun Punkte"]
    fig, axes = plt.subplots(1,2,figsize=(12,5.1),layout="constrained",sharey=True)
    for ax, sensor, title in zip(axes,("all","no_Nc"),("Sieben Sensoren", "Ohne Nc")):
        for i,(name,color) in enumerate(zip(NOISE_LABELS,(BLUE,ORANGE,RED))):
            selected=m.query("sensors==@sensor and noise==@name").set_index("group").loc[order]
            ax.scatter(selected.sd_flow_pp,np.arange(len(order))+(i-1)*.20,s=43,
                       color=color,marker=("o","s","D")[i],label=NOISE_LABELS[name])
        ax.set(yticks=np.arange(len(order)),yticklabels=labels,xscale="log",title=title,
               xlabel="Flow-Standardabweichung (pp, logarithmisch)")
        ticks=([.1,.2,.3,.5,1.] if sensor=="all" else [.3,.5,1.,2.,5.,10.])
        ax.set_xticks(ticks,[f"{val:g}".replace(".",",") for val in ticks])
        ax.axhline(2.5,color="#888",lw=.8,ls="--")
        ax.grid(True,axis="x",alpha=.25)
    axes[0].invert_yaxis()
    axes[1].legend(loc="lower right",fontsize=9)
    save(fig,out,"multipoint_noise.png")


def empirical(out,u,agg):
    fig, axes=plt.subplots(2,2,figsize=(11,7.8),layout="constrained",sharex=True)
    for col,(t, label) in enumerate(zip(("eff","flow"),("Efficiency","Flow Capacity"))):
        a,b = axes[:,col]
        theory=u.query("branch=='central'").groupby("noise")[f"sd_{t}_pp"].mean()
        xx=(.01,.1,.5,1.)
        a.plot(xx,[theory[f"iid_{i:g}"] for i in xx],color="#555",ls="--",label="Mittlere Theorie-SD")
        for method,(color,mark) in MARKS.items():
            plot=agg.query("method==@method and target==@t").sort_values("noise_pct")
            a.plot(plot.noise_pct,plot.rmse_pp,marker=mark,color=color,label=method)
            b.plot(plot.noise_pct,100*plot.coverage95,marker=mark,color=color,label=method)
        b.axhline(95,color="#555",ls="--",label="Soll 95 %")
        b.set(xscale="log",xlabel="Sensor-Standardabweichung (%)",ylim=(35,102),xticks=xx,
              xticklabels=["0,01","0,1","0,5","1"])
        a.set(yscale="log",xscale="log",title=label)
        for ax in (a,b):
            ax.grid(True,alpha=.25)
    for ax in axes[1]:
        ax.set_xticks(xx,["0,01","0,1","0,5","1"])
    axes[0,0].set_ylabel("Mittlerer Szenario-RMSE (pp)")
    axes[1,0].set_ylabel("Mittlere Intervallabdeckung (%)")
    axes[0,1].legend(fontsize=9)
    save(fig,out,"theory_vs_monte_carlo.png")


def pilot_metrics(out):
    files = sorted(out.glob("pilot_solutions_*.csv"))
    if not files:
        return
    cases = pd.concat([pd.read_csv(f) for f in files],ignore_index=True)
    cases.to_csv(out/"nonlinear_pilot_solutions.csv",index=False)
    groups=[]
    for _,row in cases.iterrows():
        for method in ("A_deg","B_deg","C"):
            prefix = "" if method=="C" else f"{method}_"
            raw = [row.get(f"{prefix}factor_eff",np.nan),row.get(f"{prefix}factor_flow",np.nan)] if method=="C"                 else [row.get(f"{method}_{t}_factor",np.nan) for t in ("eff","flow")]
            fit = np.array([raw])-1
            if method=="C" and not row["success"]:
                fit[:]=np.nan
            true=np.array([row.truth_eff_factor,row.truth_flow_factor])-1
            sd=np.array([[row.get("local_sd_eff_pp",np.nan),row.get("local_sd_flow_pp",np.nan)]])/100
            if method!="C":
                sd[:]=np.nan
            hit=np.array([bool(np.any(np.isclose(fit,0,atol=1e-8)|np.isclose(fit,-.04,atol=1e-8)))])
            groups.extend(dict(point=row.point,case=row.case,stage=row.stage,method=method,**v)
                          for v in metrics(fit,true,sd,hit,1))
    pd.DataFrame(groups).to_csv(out/"nonlinear_pilot_metrics.csv",index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=HERE)
    out=parser.parse_args().out
    u=pd.read_csv(out/"parameter_uncertainty.csv")
    m=pd.read_csv(out/"multipoint_uncertainty.csv")
    abl=pd.read_csv(out/"noise_sensor_ablation.csv")
    mc=pd.read_csv(out/"inverse_estimation_metrics.csv")
    points=list(POINT_LABELS)
    levels=["iid_0.01","iid_0.1","iid_0.5","iid_1"]
    grid=mc.query("group in @points and sensors=='all' and noise in @levels and stage=='monte_carlo'")
    variables=["mae_pp","rmse_pp","bias_pp","sd_error_pp","coverage95","interval95_mean_width_pp",
               "wrong_sign_fraction","spurious_inactive_gt_0p1pp","cross_target_mae_pp","boundary_hit_fraction"]
    agg=grid.groupby(["noise","method","target"],as_index=False)[variables].mean()
    agg["noise_pct"]=agg.noise.str.slice(4).astype(float)
    agg.to_csv(out/"monte_carlo_macro.csv",index=False)
    setup()
    uncertainty(out,u)
    nc(out,abl,m)
    ellipses(out,u,m)
    multipoint(out,m)
    empirical(out,u,agg)
    pilot_metrics(out)


if __name__=="__main__":
    main()
