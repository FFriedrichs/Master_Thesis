"""Cross-check numerical artifacts and distinguish missing tangents from valid secants."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def read(folder, key):
    return pd.read_csv(folder/f"{key}.csv")


def confirm(folder):
    states = read(folder, "operating_states")
    gating = read(folder, "analytic_gate")
    fd = read(folder, "closed_fd_endpoints")
    step = read(folder, "step_checks")
    comparison = read(folder, "auto_reconciliation")
    partial = read(folder, "prescribed_fd")
    map_check = read(folder, "component_map_checks")
    map_slope = read(folder, "analytic_map_slopes")
    shaft = read(folder,"shaft_schur_complement")
    table = read(folder,"physical_separability")
    covariance = read(folder,"weighted_information")
    assert len(states)==10 and len(fd)==44
    assert len(gating)==10 and gating["prescribed_analytic"].sum()>=6
    assert fd.valid.all(), fd.loc[~fd.valid]
    assert (fd[["HPC_mass_balance_lbm_s","HPC_energy_balance_Btu_s"]].abs().max() < [1e-7,1e-5]).all()
    assert fd[["HP_shaft_power_balance_hp","LP_shaft_power_balance_hp"]].abs().to_numpy().max()<1e-4
    both = comparison.relative_sensor_l2_gap.dropna()
    assert len(both)>=10 and both.max()<2e-6
    assert set(step.query("source=='archive' and step==.001 and center=='nominal'").point)==set(states.point)
    assert set(step.query("source=='new' and step==.00025 and center=='nominal'").point)==set(states.point)
    assert ((map_slope.derivative_high_cell-map_slope.derivative_central).abs()<2e-5).all()
    analytical_map = map_check.loc[map_check.source.eq("closed_analytic"),"absolute_gap"]
    assert analytical_map.max()<1e-6
    assert shaft.HP_map_err.max()<1e-5
    k = table.query("branch in ['central','decrease_side','increase_side']")
    consistent = ((k.Nc_change_eff_minus_1pct<0)&(k.Nc_change_flow_minus_1pct>0)).groupby(k.branch).sum().to_dict()
    assert len(k)==27 and set(consistent.values())=={9}
    ok = partial.loc[partial.valid].copy()
    assert len(ok)>200
    sensors = ["T24_degR","T30_degR","T48_degR","P24_psia","Ps30_psia","Nc_rpm","Wf_lbm_s"]
    ok.loc[ok.output.isin(sensors),"type"] = "measurement_analogs"
    columns = []
    for key, block in ok.groupby(["point","center","input","type","relative_step"]):
        expected = (block.analytic/block.output_scale).to_numpy()
        gap = ((block.analytic-block.central)/block.output_scale).to_numpy()
        relative = np.linalg.norm(gap)/max(1e-12,np.linalg.norm(expected))
        columns.append(dict(zip(("point","center","input","role","relative_step"),key),
                            relative_norm_gap=relative,
                            max_normalized_absolute_gap=block.normalized_abs_error.max()))
    checks = pd.DataFrame(columns)
    checks.to_csv(folder/"prescribed_fd_summary.csv",index=False)
    assert len(covariance) > 400 and covariance.rank_health.eq(2).all()
    results = dict(nominal_points=9, additional_degraded_centers=1, closed_endpoints=len(fd),
                   independently_prescribed_entries=len(partial), prescribed_fd_valid_entries=len(ok),
                   centers_closed_analytic=int(gating.closed_analytic.sum()),
                   centers_reduced_analytic=int(gating.prescribed_analytic.sum()),
                   maximum_split_vs_closed_relative_sensor_gap=both.max(),
                   maximum_scaled_map_closure_gap=analytical_map.max(),
                   max_open_fd_relative_measurement_gap=checks.query("role=='measurement_analogs'").relative_norm_gap.max(),
                   nc_signs_by_finite_difference_branch=consistent,
                   historical_weight_covariance_cases=covariance.covariance.nunique(),
                   theoretical_noNc_free_single_point_identity="checked in summarize.py",
                   numerical_method="analytic derivatives qualified against independent closed and prescribed finite differences")
    (folder/"verification.json").write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results,indent=2))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    confirm(cli.parse_args().out)
