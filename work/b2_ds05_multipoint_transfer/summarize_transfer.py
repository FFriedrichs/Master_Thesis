"""Paired DS05 summaries, independent consistency checks and publication charts."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from evaluate_transfer import FLIGHT, RUN, TARGETS, pearson
from train_transfer import B, CONFIG, HERE, sensor_indices

BLUE="#146482"
TEAL="#26816e"
ORANGE="#b25d25"
RED="#a83c51"
GRAY="#607488"
COLORS={"S0":GRAY,"S1":BLUE,"S2":"#7f6991","S3":ORANGE,"S4":"#5687a3","S5":TEAL,"S5e":RED}
METHOD_LABEL={"S0":"S0 Zufall","S1":"S1 Zeitlich","S2":"S2 Ähnlich","S3":"S3 Diversität",
              "S4":"S4 Referenzabdeckung","S5":"S5 Information/Fallback","S5e":"S5e Proxy"}
SETS={"full14":"14 Sensoren","analog7":"7 Analoga","full_noNc":"14 ohne Nc","analog_noNc":"7 ohne Nc",
      "full_noPs30":"14 ohne Ps30","full_noWf":"14 ohne Wf"}


def paired_effects(out,flights):
    idx=["sensor_set","disturbance","noise_seed","budget","engine","cycle"]
    sub=flights.loc[flights.budget.lt(64)].copy()
    for t in TARGETS:
        sub[f"abs_{t}"]=sub[f"err_{t}"].abs()
    base_agg={f"reference_{t}":(f"abs_{t}","mean") for t in TARGETS}
    comparators=[]
    for baseline,methods in {"S0":["S1","S2","S3","S4","S5","S5e"],
                             "S1":["S3","S5"],"S3":["S5","S5e"],"S5e":["S5"]}.items():
        base=sub.loc[sub.method.eq(baseline)].groupby(idx,as_index=False).agg(**base_agg)
        joined=sub.loc[sub.method.isin(methods)].merge(base,on=idx,validate="many_to_one")
        for t in TARGETS:
            joined[f"delta_{t}"]=joined[f"abs_{t}"]-joined[f"reference_{t}"]
            joined[f"better_{t}"]=(joined[f"delta_{t}"]<-1e-12).astype(float)
        group=[*RUN,"engine"]
        agg=dict(n_flights=("cycle","size"))
        for t in TARGETS:
            agg.update({f"mean_delta_{t}":(f"delta_{t}","mean"),f"median_delta_{t}":(f"delta_{t}","median"),
                        f"fraction_better_{t}":(f"better_{t}","mean")})
        for label,rows in [("all",joined),("strong_flow",joined.loc[joined.actual_flow.le(CONFIG["strong_flow_limit"])]),
                           ("information_available",joined.loc[~joined.insufficient_information_coverage]),
                           ("information_insufficient",joined.loc[joined.insufficient_information_coverage])]:
            comparators.append(rows.groupby(group,as_index=False).agg(**agg).assign(subset=label,baseline=baseline))
    pd.concat(comparators,ignore_index=True).to_csv(out/"paired_selection_effects.csv",index=False)


def nc_within_flight(out):
    ids=pd.read_csv(out/"candidate_rows.csv")
    with np.load(out/"candidate_arrays.npz",allow_pickle=False) as data:
        w=data["w"]
    rows=[]
    for e in B.ENGINES:
        with np.load(out/f"fold_{e}_reference.npz",allow_pickle=False) as f:
            held=f["held"]; nc=f["held_r"][:,B.SENSORS.index("Nc")]
        f=pd.DataFrame(w[held],columns=B.W).assign(Nc=nc,cycle=ids.cycle.to_numpy()[held])
        centered=f.drop(columns="cycle")-f.groupby("cycle").transform("mean")
        for variable in B.W:
            rows.append(dict(engine=e,variable=variable,n_points=len(f),n_flights=f.cycle.nunique(),
                             pearson_pooled_within_flight=pearson(centered.Nc,centered[variable])))
    pd.DataFrame(rows).to_csv(out/"nc_within_flight_operating_association.csv",index=False)


def check_outputs(out,flights):
    ids=pd.read_csv(out/"candidate_rows.csv")
    locked=ids.set_index("h5_row")
    selection=pd.read_csv(out/"flight_point_selections.csv")
    n=config_selection_checks(selection,locked)
    detail=pd.read_csv(out/"empirical_information_diagnostics.csv",
                       usecols=["h5_row","sensor_set","qualified_information"])
    by_sensor={name:set(block.h5_row) for name,block in detail.loc[detail.qualified_information].groupby("sensor_set")}
    for row in selection.loc[selection["mode"].eq("qualified_information")].itertuples():
        assert set(map(int,row.selected_h5_rows.split())).issubset(by_sensor[row.sensor_set])
    n_matrices=0
    for engine in B.ENGINES:
        with np.load(out/f"fold_{engine}_information.npz",allow_pickle=False) as fold:
            for name in sensor_indices():
                matrices=fold[f"fim_{name}"]
                nonzero=np.trace(matrices,axis1=1,axis2=2)>0
                assert (np.linalg.eigvalsh(matrices[nonzero])[:,0]>0).all()
                n_matrices+=int(nonzero.sum())
    print(f"Checked positive definiteness of {n_matrices:,} eligible information matrices.",flush=True)
    cfg=CONFIG
    base=pd.read_csv(out/"baseline_reproduction.csv")
    assert len(base)==12 and base.matched.all() and base.max_abs_prediction_delta.max()<=1e-12
    assert len(flights)==390*len(pd.read_csv(out/"prediction_scenarios.csv"))*(3*(len(cfg["selection_seeds"])+6)+1)
    assert flights.groupby(["scenario_id","method","selection_seed","budget"]).size().eq(390).all()
    for t in TARGETS:
        np.testing.assert_allclose(flights[f"pred_{t}"]-flights[f"actual_{t}"],flights[f"err_{t}"],atol=5e-12,rtol=0.)
    table=pd.read_csv(out/"metrics_by_engine.csv")
    for subset,group in table.groupby("subset"):
        pool=flights if subset=="all" else flights.loc[flights.actual_flow.le(CONFIG["strong_flow_limit"])]
        for t in TARGETS:
            actual=group.set_index([*RUN,"engine"]).sort_index()
            z=pool.assign(sq=pool[f"err_{t}"]**2,abs=pool[f"err_{t}"].abs()).groupby([*RUN,"engine"]).agg(
                n=("cycle","size"),mae=("abs","mean"),mse=("sq","mean"),bias=(f"err_{t}","mean")
            ).sort_index()
            assert actual.n_flights.equals(z.n.rename("n_flights"))
            for metric,ref in (("MAE",z.mae),("RMSE",np.sqrt(z.mse)),("bias",z.bias)):
                np.testing.assert_allclose(actual[f"{metric}_{t}"],ref,atol=1e-11,rtol=0.)
    archive=pd.read_csv(out/"cross_target_comparison.csv")
    replay=archive.query("comparison=='historical_W_row_replay' and sensor_set=='full14' and disturbance=='clean'")
    assert int(replay.query("scope=='all' and target=='flow'").n_correct_direction.iloc[0])==659
    difficult=replay.query("scope=='within_1–4' and target=='flow'").iloc[0]
    assert difficult.n_pairs==26 and difficult.n_correct_direction==0
    print(f"Checked {n:,} unique in-flight selections, {len(flights):,} flight predictions, "
          f"{len(table):,} per-engine metric records and exact W contrast replay.",flush=True)


def config_selection_checks(selection,locked):
    texts=selection.selected_h5_rows.str.split()
    counts=np.array([len(set(x)) for x in texts])
    assert np.array_equal(counts,selection.budget)
    assert not selection.duplicated(["sensor_set",*FLIGHT,"method","selection_seed","budget"]).any()
    assert np.array_equal(selection.budget.eq(64),selection.method.eq("S64"))
    s5=selection.loc[selection.method.eq("S5")]
    assert np.array_equal(s5.n_information_candidates.ge(s5.budget),s5["mode"].eq("qualified_information"))
    fallback=selection.loc[selection.method.eq("S5e")].set_index(["sensor_set",*FLIGHT,"budget"])
    unfit=s5.loc[s5["mode"].eq("proxy_fallback")].set_index(["sensor_set",*FLIGHT,"budget"])
    assert np.array_equal(unfit.selected_h5_rows,fallback.loc[unfit.index].selected_h5_rows)
    invariant=selection.loc[selection.method.isin(("S0","S1","S2","S3","S4","S64"))]
    assert invariant.groupby([*FLIGHT,"method","selection_seed","budget"]).selected_h5_rows.nunique().eq(1).all()
    pooled=selection.groupby(FLIGHT)
    for (engine,cycle),block in pooled:
        full=locked[(locked.engine==engine)&(locked.cycle==cycle)].index.astype(str)
        seen=set(" ".join(block.selected_h5_rows).split())
        assert len(full)==64 and seen==set(full)
    return len(selection)


def plots(out):
    frame=pd.read_csv(out/"measurement_budget_comparison.csv")
    abl=pd.read_csv(out/"sensor_ablation.csv").query("engine_group=='all' and subset=='all'")
    coverage=pd.read_csv(out/"flight_coverage_summary.csv").query("sensor_set in ['full14','full_noNc'] and budget==8")
    plt.rcParams.update({"axes.spines.right":False,"axes.spines.top":False,"axes.axisbelow":True,"font.size":11})
    def save(fig,name):
        fig.savefig(out/name,dpi=160,bbox_inches="tight")
        plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(11,4.7),layout="constrained")
    order=list(SETS)
    tab=abl.set_index("sensor_set").loc[order]
    for t,ax,title in zip(TARGETS,axes,("HPC Efficiency","HPC Flow Capacity")):
        ax.barh(np.arange(len(tab)),tab[f"MAE_{t}"]*100,
                color=[BLUE if s=="full14" else ORANGE if "noNc" in s else TEAL for s in order])
        ax.set(yticks=np.arange(len(tab)),yticklabels=list(SETS.values()),title=title,
               xlabel="Flug-MAE, Engine-Makro (pp)")
        ax.invert_yaxis(); ax.grid(axis="x",alpha=.22)
    save(fig,"sensor_ablation.png")
    fig,axes=plt.subplots(2,2,figsize=(12,7.6),layout="constrained",sharex=True)
    source=frame.query("subset=='all' and engine_group=='all' and disturbance=='clean'")
    for row,name in enumerate(("full14","full_noNc")):
        for i,t in enumerate(TARGETS):
            ax=axes[row,i]; records=source.query("sensor_set==@name")
            control=records.query("method=='S64'")[f"MAE_{t}"].iloc[0]*100
            for method in COLORS:
                x=records.query("method==@method").set_index("budget").loc[[4,8,16]]
                ax.plot(range(4),np.r_[x[f"MAE_{t}"].to_numpy()*100,control],
                        marker="o",ms=3,c=COLORS[method],label=METHOD_LABEL[method])
            ax.set(xticks=range(4),xticklabels=[4,8,16,64],title=f"{SETS[name]} · {'Efficiency' if t=='eff' else 'Flow'}")
            ax.grid(axis="y",alpha=.22)
            if i==0: ax.set_ylabel("Flug-MAE (pp)")
            if row==1: ax.set_xlabel("Messpunkte pro Flug")
    axes[0,1].legend(fontsize=8,frameon=False)
    save(fig,"measurement_budgets.png")
    fig,axes=plt.subplots(1,2,figsize=(11.3,4.5),layout="constrained",sharey=True)
    for ax,name in zip(axes,("full14","full_noNc")):
        r=coverage.query("sensor_set==@name").sort_values("engine")
        ax.bar(np.arange(6)-.17,100*r.proportion_info_used,width=.32,color=TEAL,label="S5 mit belastbarer lokaler Information")
        ax.bar(np.arange(6)+.17,100*r.proportion_healthy_poor,width=.32,color=ORANGE,label="Schwache gesunde Abdeckung")
        ax.set(title=SETS[name],xticks=np.arange(6),xticklabels=B.ENGINES,ylim=(0,100),xlabel="Ausgelassene Engine")
        ax.grid(axis="y",alpha=.22)
    axes[0].set_ylabel("Anteil der Flüge bei Budget 8 (%)")
    axes[1].legend(fontsize=8,frameon=False,loc="best")
    save(fig,"information_coverage.png")
    fig,axes=plt.subplots(1,2,figsize=(11.4,4.7),layout="constrained")
    labels=["Original","Nc-Rauschen 0,1 %","Nc-Rauschen 0,5 %","Flugoffset 0,1 %","Flugoffset 0,5 %"]
    order=["clean","Nc_iid_0.1","Nc_iid_0.5","Nc_offset_0.1","Nc_offset_0.5"]
    source=frame.query("subset=='all' and engine_group=='all' and sensor_set=='full14' and budget==8")
    for ax,t,title in zip(axes,TARGETS,("Efficiency","Flow Capacity")):
        for method in ("S0","S1","S3","S5","S5e"):
            r=source.query("method==@method").set_index("disturbance").loc[order]
            ax.plot(range(len(order)),r[f"MAE_{t}"]*100,c=COLORS[method],marker="o",ms=4,label=METHOD_LABEL[method])
        ax.set(xticks=range(len(order)),xticklabels=labels,title=title)
        ax.tick_params(axis="x",rotation=27)
        ax.grid(axis="y",alpha=.22)
    axes[0].set_ylabel("Flug-MAE, Engine-Makro (pp)")
    axes[1].legend(fontsize=8,frameon=False)
    save(fig,"nc_robustness.png")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=HERE)
    args=parser.parse_args()
    flights=pd.read_csv(args.out/"metrics_by_flight.csv")
    check_outputs(args.out,flights)
    paired_effects(args.out,flights)
    nc_within_flight(args.out)
    plots(args.out)


if __name__=="__main__":
    main()
