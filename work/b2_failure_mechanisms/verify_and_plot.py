"""Recompute paired quantities and generate figures from the diagnostic outputs."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import HERE,TRANSFER,ENGINES,CONTRAST,load_pool,difficult

BLUE="#146482"
TEAL="#26816e"
ORANGE="#b25d25"
RED="#a83c51"
GRAY="#607488"


def verify(out, raw, influence, pair, ff, support):
    ids,_,_,_=load_pool()
    source=pd.read_csv(TRANSFER/"metrics_by_flight.csv",usecols=[
        "engine","cycle","method","budget","sensor_set","disturbance","noise_seed","err_eff","err_flow"])
    source=source.loc[source.method.isin(["S4","S5"])]
    per=["sensor_set","disturbance","noise_seed","budget","engine","cycle"]
    original=source.pivot(index=per,columns="method",values=["err_eff","err_flow"]).sort_index()
    for t,frame in raw.groupby("target"):
        ordered=frame.set_index(per).sort_index()
        assert ordered.index.equals(original.index)
        delta=abs(original[f"err_{t}","S5"])-abs(original[f"err_{t}","S4"])
        np.testing.assert_allclose(ordered.paired_delta_abs_S5_minus_S4,delta,atol=5e-12,rtol=0.)
    aggregate=influence.groupby(["sensor_set","disturbance","budget","target"])
    for _,rows in aggregate:
        assert len(rows)==6
        np.testing.assert_allclose(rows.macro_delta_all_engines,rows.mean_delta.mean(),atol=1e-14)
        for row in rows.itertuples():
            np.testing.assert_allclose(row.macro_delta_if_engine_omitted,
                                       rows.loc[rows.engine.ne(row.engine),"mean_delta"].mean(),atol=1e-14)
    core,pairs=difficult(ids)
    links=pd.read_csv(out/"archived_26_exact_matched_links.csv")
    pd.testing.assert_frame_equal(links,pairs.drop(columns=["idx_a","idx_b"]).reset_index(drop=True),check_exact=False,atol=1e-15,rtol=0.)
    for ctrl,kind,n in (("outer_by_engine","full14",0),("outer_by_engine","full_noNc",14),
                        ("common_reference","common_full14",21),("separate_archived_references","common_full14",20)):
        selected=pair.query("comparison!='selected_flight_means' and sensor_set==@kind and reference_control==@ctrl")
        assert len(selected)==26 and selected.flow_direction_correct.sum()==n
    assert len(support)==24960 and support.h5_row.is_unique
    assert support.loc[support.joint_target_and_W_covered,"local_joint_hull"].all()
    assert len(ff)==2*24960 and ff["rank"].eq(2).all() and (ff.sigma_min>0).all()
    fields=pd.read_csv(out/"nested_forward_folds.csv")
    assert len(fields)==30 and not fields.duplicated(["outer_engine","inner_engine"]).any()
    for row in fields.itertuples():
        train=set(map(int,row.training_engines.split("|")))
        assert len(train)==4 and row.inner_engine not in train and row.outer_engine not in train
    print(f"Checked {len(raw):,} paired flight-target errors, {len(influence):,} engine contributions, "
          f"{len(pairs):,} exact archived row links, 30 nested splits and {len(ff):,} sensitivity records.")


def score_plot(out, a, influence):
    fig,ax=plt.subplots(1,2,figsize=(11.7,4.7),layout="constrained")
    r=influence.query("sensor_set=='full14' and disturbance=='clean' and target=='flow'")
    for j,k in enumerate([4,8,16]):
        x=r.query("budget==@k").sort_values("engine")
        ax[0].bar(np.arange(6)+(j-1)*.25,x.mean_delta*100,width=.22,color=[GRAY,TEAL,BLUE][j],label=str(k))
    ax[0].set(xticks=np.arange(6),xticklabels=ENGINES,xlabel="Ausgelassene Engine",
              title="Flow · Beitrag je Engine")
    ax[0].set_ylabel("MAE-Differenz S5 minus S4 (pp)")
    ax[0].legend(title="Messpunkte")
    table=a.query("sensor_set=='full14' and disturbance=='clean' and budget==8 and target=='flow'")
    groups=["weak","moderate","strong"]
    box=ax[1].boxplot([table.loc[table.flow_severity.eq(g),"paired_delta_abs_S5_minus_S4"]*100
                      for g in groups],tick_labels=["Schwach · 329","Mittel · 51","Stark · 10"],showfliers=False,
                      patch_artist=True,medianprops={"color":"white","linewidth":1.6})
    for color,patch in zip([GRAY,BLUE,ORANGE],box["boxes"]):
        patch.set_facecolor(color)
    ax[1].set(title="Acht Messpunkte · Verteilung je Flug",xlabel="Flow-Degradation und Zahl der Flüge",
              ylabel="Paarweise absolute Fehlerdifferenz (pp)")
    for sub in ax:
        sub.axhline(0,color="#555",lw=.8); sub.grid(axis="y",alpha=.22)
    fig.savefig(out/"s4_s5_engine_and_severity.png",dpi=165,bbox_inches="tight")
    plt.close(fig)


def contrast_plot(out,d):
    fig,ax=plt.subplots(1,2,figsize=(12,4.8),layout="constrained")
    nc=pd.read_csv(out/"sensor_residual_contrast_analysis.csv").query(
        "comparison=='historical_W_rows' and sensor_set=='full14' and sensor=='Nc'")
    nc=nc.groupby("contrast_id")[["residual_delta","raw_delta","expected_reference_delta"]].mean()
    base=d.query("comparison=='historical_W_rows' and sensor_set=='full14'").set_index("contrast_id")
    no=d.query("comparison=='historical_W_rows' and sensor_set=='full_noNc'").set_index("contrast_id")
    common=d.query("sensor_set=='common_full14' and reference_control=='common_reference'").set_index("contrast_id")
    for x,label,color,marker in ((base,"Zwei getrennte R-Modelle",RED,"x"),(no,"Zwei Modelle ohne Nc",ORANGE,"o"),
                                  (common,"Ein gemeinsames R-Modell",TEAL,"s")):
        ax[0].scatter(x.true_flow_delta*100,x.pred_flow_delta*100,label=label,c=color,marker=marker,s=31,alpha=.72)
    xx=np.array([-1.25,-.45])
    ax[0].plot(xx,xx,c=GRAY,ls="--",lw=1,label="Ist = Schätzung")
    ax[0].axhline(0,c=GRAY,lw=.8)
    ax[0].set(title="Richtung der Flow-Kontraste",xlabel="Tatsächliches Flow-Delta (pp)",
              ylabel="Geschätztes Flow-Delta (pp)")
    ax[0].legend(fontsize=8,frameon=False)
    for col,name,color in (("raw_delta","Rohes Nc",GRAY),("expected_reference_delta","Healthy Reference",ORANGE),
                           ("residual_delta","Nc-Residual",TEAL)):
        shape=nc.join(base.true_flow_delta)
        ax[1].scatter(shape.true_flow_delta*100,shape[col],label=name,c=color,s=28,alpha=.7)
    ax[1].axhline(0,c=GRAY,lw=.8)
    ax[1].set(title="Nc-Differenzen auf denselben Zeilen",xlabel="Tatsächliches Flow-Delta (pp)",ylabel="Nc-Delta (rpm)")
    ax[1].legend(fontsize=8,frameon=False)
    fig.savefig(out/"matched_contrast_mechanisms.png",dpi=165,bbox_inches="tight")
    plt.close(fig)


def reference_plot(out):
    data=pd.read_csv(out/"early_Nc_and_late_flow_bias.csv")
    fig,ax=plt.subplots(1,2,figsize=(11.6,4.5),layout="constrained")
    for j,(win,color) in enumerate([(5,ORANGE),(10,BLUE),(15,TEAL)]):
        p=data.query("window==@win").sort_values("engine")
        ax[0].bar(np.arange(6)+(j-1)*.23,p.early_Nc_mean,color=color,width=.21,label=str(win))
        ax[1].scatter(p.early_Nc_mean,p.late_flow_bias*100,c=color,s=40,label=str(win))
        if win==10:
            for d in p.itertuples():
                ax[1].annotate(str(d.engine),(d.early_Nc_mean,d.late_flow_bias*100),
                               xytext=(5,4),textcoords="offset points",color=BLUE,fontsize=9)
    ax[0].set(xticks=np.arange(6),xticklabels=ENGINES,xlabel="Engine",ylabel="Frühes Nc-Residual (rpm)",
              title="Sensitivität gegenüber dem Referenzfenster")
    ax[1].set(title="Frühes Nc und später Flow-Bias",xlabel="Frühes Nc-Residual (rpm)",ylabel="Später Flow-Bias (pp)")
    for x in ax:
        x.axhline(0,c=GRAY,lw=.8); x.grid(axis="y",alpha=.22)
    ax[0].legend(title="Frühe Zyklen",frameon=False)
    fig.savefig(out/"healthy_reference_offsets.png",dpi=165,bbox_inches="tight")
    plt.close(fig)


def forward_plot(out,feasible,fd,s):
    fig,ax=plt.subplots(1,2,figsize=(12.1,4.7),layout="constrained")
    rr=feasible.query("role=='outer' and subset=='all' and sensor_set=='full14'")
    for i,(name,label,color) in enumerate([
        ("W_only","Nur W",GRAY),("eff_only","W + Efficiency",ORANGE),
        ("flow_only","W + Flow",BLUE),("joint","W + beide",TEAL)
    ]):
        r=rr.query("model==@name").sort_values("evaluated_engine")
        ax[0].bar(np.arange(6)+(i-1.5)*.2,r.rmse_normalized,width=.18,color=color,label=label)
    ax[0].set(title="Vorwärtsfehler bei vorgegebenen wahren Zielen",ylabel="Sensor-RMSE in Trainings-SD",
              xlabel="Ausgelassene Engine",xticks=np.arange(6),xticklabels=ENGINES)
    ax[0].legend(frameon=False,fontsize=8,ncol=2)
    d=s.groupby("engine")[["adequate_W_coverage","joint_target_and_W_covered"]].mean().sort_index()
    st=fd.groupby(["engine","sensor_set"]).stable_axes.mean().unstack()
    ax[1].bar(np.arange(6)-.27,100*d.adequate_W_coverage,width=.17,label="W abgedeckt",color=GRAY)
    ax[1].bar(np.arange(6)-.09,100*d.joint_target_and_W_covered,width=.17,label="W und Zielpaar",color=BLUE)
    ax[1].bar(np.arange(6)+.09,100*st.full14,width=.17,label="Stabile Achsen mit Nc",color=TEAL)
    ax[1].bar(np.arange(6)+.27,100*st.full_noNc,width=.17,label="Stabile Achsen ohne Nc",color=ORANGE)
    ax[1].set(xticks=np.arange(6),xticklabels=ENGINES,xlabel="Ausgelassene Engine",
              title="Abdeckung und Stabilität",ylabel="Anteil der Kandidaten (%)",ylim=(0,120))
    ax[1].legend(loc="upper center",frameon=False,fontsize=8,ncol=2)
    for x in ax:
        x.grid(axis="y",alpha=.22)
    fig.savefig(out/"forward_model_and_support.png",dpi=165,bbox_inches="tight")
    plt.close(fig)


def main(out):
    plt.rcParams.update({"axes.spines.right":False,"axes.spines.top":False,"axes.axisbelow":True,"font.size":11})
    def read(name):
        return pd.read_csv(out/f"{name}.csv")
    raw=read("s4_s5_paired_analysis"); influence=read("engine_influence_analysis")
    pair=read("difficult_flow_contrasts"); sensitivity=read("forward_sensitivity_diagnostics")
    support=read("local_target_support"); feasibility=read("forward_model_feasibility")
    verify(out,raw,influence,pair,sensitivity,support)
    score_plot(out,raw,influence); contrast_plot(out,pair); reference_plot(out); forward_plot(out,feasibility,sensitivity,support)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    main(cli.parse_args().out)
