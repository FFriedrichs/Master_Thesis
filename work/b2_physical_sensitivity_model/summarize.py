"""Calculate component accounts, numerical verification and noise-whitened diagnostics."""
import argparse
from itertools import product
from hashlib import file_digest
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from equilibrium import HERE, HP_INDEX, KEYS, SENSORS, STATES, WORK
from map_terms import Map, OUTPUTS, calibrated_rises, map_scales
sys.path.insert(0,str(WORK/"b2_mathematical_framework"))
from linear_information import design_fields, geometry, information_fields, noise_fields
from run_pycycle import noise_cov

PHASE1 = WORK/"b2_operating_identifiability"
PHASE52A = WORK/"b2_thermodynamic_framework"
NORMS = ["iid_0.1", "hetero", "hetero_corr", "nc_0.5"]
AXES = ("eff","flow")
NC = SENSORS.index("Nc_rpm")


def source_tables(folder):
    aggregate = lambda name: pd.concat([pd.read_csv(x) for x in sorted(folder.glob(f"{name}_*.csv"))], ignore_index=True)
    state, matrices, closures = [aggregate(k) for k in ("states", "matrices", "closure")]
    endpoints, open_fd, gate = [aggregate(k) for k in ("closed_endpoints","prescribed_fd","analytic_gate")]
    assert len(state)==10 and not state.duplicated(["point","center"]).any()
    assert state.query("center=='nominal'").point.nunique()==9
    assert not endpoints.duplicated(["point","center","axis","step","sign"]).any()
    assert len(gate)==10 and len(endpoints)==44
    assert len(open_fd) in [(len(STATES)+4)*(len(STATES)+len(KEYS))*k for k in (1,2)]
    assert len(closures)==int(gate.prescribed_analytic.sum())*len(STATES)
    assert not matrices.duplicated(["point","center","matrix","input","output"]).any()
    # Values near zero on a balanced shaft use a physical power scale, not a relative-to-zero scale.
    scales = state.set_index(["point","center"]).HPC_shaft_power_hp
    nets = open_fd.output.isin(["HP_shaft_power_balance_hp","LP_shaft_power_balance_hp"])
    local_scale = scales.reindex(pd.MultiIndex.from_frame(open_fd.loc[nets,["point","center"]])).to_numpy()
    open_fd.loc[nets,"normalized_abs_error"] *= open_fd.loc[nets,"output_scale"].to_numpy()/local_scale
    open_fd.loc[nets,"output_scale"] = local_scale
    return state, matrices, closures, endpoints, open_fd, gate


def get(frame, matrix, outputs, inputs=AXES):
    return frame.loc[frame.matrix.eq(matrix)].pivot(index="output",columns="input",values="value").reindex(
        index=list(outputs),columns=list(inputs)).to_numpy()


def scale_for(point):
    values = np.maximum(1e-12, np.abs(point[KEYS].to_numpy(dtype=float)))
    for key in ("HP_shaft_power_balance_hp","LP_shaft_power_balance_hp"):
        values[KEYS.index(key)] = point.HPC_shaft_power_hp
    return values


def compare_totals(states, matrices):
    outputs, totals = [], []
    for _, point in states.iterrows():
        tag = dict(point=point.point, center=point.center)
        f = matrices.query("point==@point.point and center==@point.center")
        d = {key:get(f,key,KEYS) for key in ("direct","mediated","sum","closed_y")}
        norm = scale_for(point)
        for k,output in enumerate(KEYS):
            for j,axis in enumerate(AXES):
                values = {key:d[key][k,j] for key in d}
                outputs.append(dict(**tag, output=output, factor=axis, output_scale=norm[k], **values,
                                    normalized_direct=values["direct"]/norm[k],
                                    normalized_mediated=values["mediated"]/norm[k],
                                    normalized_closure_total=values["sum"]/norm[k],
                                    normalized_closed_auto=values["closed_y"]/norm[k]))
        idx = [KEYS.index(s) for s in SENSORS]
        diff = (d["sum"]-d["closed_y"])/norm[:,None]
        for j,axis in enumerate(AXES):
            denom = np.linalg.norm(d["closed_y"][idx,j]/norm[idx])
            totals.append(dict(**tag,axis=axis,relative_sensor_l2_gap=np.linalg.norm(diff[idx,j])/denom,
                               max_absolute_normalized_output_gap=np.max(abs(diff[:,j])),
                               max_absolute_relative_state_gap=np.max((np.abs(get(f,"dz",STATES)-get(f,"closed_z",STATES))
                                                               /point[list(STATES)].to_numpy(dtype=float)[:,None])[:,j])))
    return pd.DataFrame(outputs), pd.DataFrame(totals)


def central_tables(states, new, direct):
    archive = pd.read_csv(PHASE1/"simulation_runs.csv").query("phase=='step'").copy()
    archive["center"] = "nominal"
    archive["sign"] = archive.direction.astype(int)
    # Derive archived Ncorr only from the actual HPC-inlet total temperature.
    from pycycle.constants import T_STDeng
    archive["HPC_corrected_speed_rpm"] = archive.Nc_rpm/np.sqrt(archive.hpc_Tt_in_degR/T_STDeng)
    groups = []
    summaries = []
    for origin, bank in [("archive",archive),("new",new)]:
        for (pt,c,axis,h), endpoints in bank.groupby(["point","center","axis","step"]):
            if origin=="archive" and h!=.001 and pt!="REF":
                continue
            assert len(endpoints)==2 and set(endpoints.sign)=={-1,1}
            nominal = states.query("point==@pt and center==@c").iloc[0]
            key = dict(point=pt, center=c, axis=axis, step=h, source=origin)
            low, high = (endpoints.loc[endpoints.sign==j].iloc[0] for j in (-1,1))
            if not (bool(low.valid) and bool(high.valid)):
                summaries.append(dict(**key,valid=False,error=f"{low.get('error','')}|{high.get('error','')}"))
                continue
            varied = []
            for name in endpoints.filter(regex="_cell$").columns:
                if not pd.isna(low[name]) and low[name]!=high[name]:
                    varied.append(name[:-5])
            comparable = [s for s in KEYS if s in endpoints and np.isfinite(low[s]) and np.isfinite(high[s])]
            partial = direct.query("point==@pt and center==@c and factor==@axis").set_index("output")
            assert set(SENSORS).issubset(comparable)
            cases = []
            for output, scale in zip(KEYS,scale_for(nominal)):
                if output not in comparable:
                    continue
                left, right = (nominal[output]-low[output])/h/scale, (high[output]-nominal[output])/h/scale
                jj = partial.loc[output]
                cases.append(dict(**key, output=output, central=(left+right)/2, decrease_side=left, increase_side=right,
                                  auto_closed=jj.normalized_closed_auto, auto_reduced=jj.normalized_closure_total))
            b = pd.DataFrame(cases).set_index("output").loc[SENSORS]
            norm = np.linalg.norm(b.central)
            asym = np.linalg.norm(b.decrease_side-b.increase_side)/norm
            summaries.append(dict(**key,valid=True,relative_sensor_gap_closed=np.linalg.norm(b.central-b.auto_closed)/norm,
                                  relative_sensor_gap_reduced=np.linalg.norm(b.central-b.auto_reduced)/norm,
                                  relative_auto_to_decrease=np.linalg.norm(b.decrease_side-b.auto_closed)/norm,
                                  relative_auto_to_increase=np.linalg.norm(b.increase_side-b.auto_closed)/norm,
                                  relative_minus_plus_gap=asym,changed_interpolation_coordinates="|".join(varied)))
            groups.extend(cases)
    return pd.DataFrame(groups),pd.DataFrame(summaries)


def map_account(states, matrices, finite):
    checks, terms, closure, maprows, subblocks, fixed_nc = [], [], [], [], [], []
    for _, row in states.iterrows():
        tag = dict(point=row.point,center=row.center)
        table = matrices.query("point==@row.point and center==@row.center")
        m = Map(row.hpc_alphaMap)
        n, r = row.hpc_NcMap, row.hpc_RlineMap
        base, local = m.evaluate(n,r)
        calibrated = 1.+(base[2]-1)*row.off_design_s_PR
        np.testing.assert_allclose([*(base[:2]*map_scales(row)[:2]),calibrated],
                                   [row.hpc_eff,row.hpc_Wc_lbm_s,row.hpc_PR],rtol=5e-8,atol=1e-8)
        fn = np.array([row.factor_eff,row.factor_flow])
        for i,j in enumerate(("n","r")):
            pt = np.array([n,r])
            h = 2e-6
            plus, minus = pt+np.eye(2)[i]*h, pt-np.eye(2)[i]*h
            difference = (m.evaluate(*plus)[0]-m.evaluate(*minus)[0])/(2*h)
            left = m.evaluate(*pt,side=(-1 if i==0 else 1,-1 if i==1 else 1))[1][:,i]
            for k, variable in enumerate(OUTPUTS):
                maprows.append(dict(**tag, coordinate=j, map_output=variable, nominal=base[k],
                                    derivative_high_cell=local[k,i], derivative_low_cell=left[k],
                                    derivative_central=difference[k], step=h,
                                    central_vs_selected_gap=abs(difference[k]-local[k,i])))
        grad_log = local/base[:,None]
        grad_log[2] = local[2]*row.off_design_s_PR/calibrated
        directions = get(table,"closed_y",KEYS)
        source = "closed_analytic"
        if not np.isfinite(directions).all():
            frame = finite.query("point==@row.point and center==@row.center and source=='new'")
            if frame.empty:
                frame = finite.query("point==@row.point and center==@row.center and step==.001")
            step = frame.step.min()
            directions = frame.query("step==@step").pivot(index="output",columns="axis",values="central").reindex(
                index=KEYS,columns=AXES).to_numpy()*scale_for(row)[:,None]
            source = f"central_at_{step:g}"
        def slope(keys):
            return directions[[KEYS.index(key) for key in keys], :]
        operated = slope(["hpc_NcMap","hpc_RlineMap"])
        log_t = slope(["hpc_Tt_in_degR"])[0]/row.hpc_Tt_in_degR
        log_p = slope(["hpc_Pt_in_psia"])[0]/row.hpc_Pt_in_psia
        reconstructed = grad_log@operated
        reconstructed[0,0] += 1/fn[0]
        reconstructed[1,1] += 1/fn[1]
        corrected_flow = reconstructed[1]-log_t/2+log_p
        speed = slope(["Nc_rpm"])[0]/row.Nc_rpm
        measured_slopes = slope(["hpc_eff","hpc_Wc_lbm_s","hpc_PR","hpc_W_in_lbm_s","HPC_corrected_speed_rpm"])
        divisors = row[["hpc_eff","hpc_Wc_lbm_s","hpc_PR","hpc_W_in_lbm_s","HPC_corrected_speed_rpm"]].to_numpy(float)
        for i,key in enumerate(("eff","Wc","PR","actual_mass","Nc_corr")):
            desired = measured_slopes[i]/divisors[i]
            explicit = np.vstack([reconstructed,corrected_flow,speed-log_t/2])[i]
            for j,axis in enumerate(AXES):
                checks.append(dict(**tag,variable=key,axis=axis,explicit=explicit[j],reference=desired[j],source=source,
                                   absolute_gap=abs(explicit[j]-desired[j])))
        py_power = slope(["HPC_shaft_power_hp"])[0]/row.HPC_shaft_power_hp
        for typ, (rise, kt, kpi) in zip(("constant","variable_cp"),calibrated_rises(row.hpc_Tt_in_degR*5/9,row.hpc_PR)):
            local_gradient = grad_log[1]-grad_log[0]+kpi*grad_log[2]
            coord_terms = local_gradient[:,None]*operated
            direct = np.array([-1/fn[0],1/fn[1]])
            t_term = (kt-.5)*log_t
            total = direct+coord_terms.sum(0)+log_p+t_term
            for j,axis in enumerate(AXES):
                terms.append(dict(**tag,properties=typ,axis=axis,source=source,direct_map=direct[j],
                                  indirect_n=coord_terms[0,j],indirect_r=coord_terms[1,j],
                                  indirect_inlet_pressure=log_p[j],indirect_inlet_temperature=t_term[j],
                                  sum_caloric=total[j],pycycle_closed_power=py_power[j],
                                  abs_power_derivative_error=abs(py_power[j]-total[j]),
                                  T_s_enthalpy_rise_J_kg=rise))
        rz, rt = get(table,"r_z",STATES,STATES), get(table,"r_theta",STATES)
        if not np.isfinite(rz).all():
            continue
        turb = get(table,"r_z_scaled",STATES,STATES)[5:,5:]
        s = np.linalg.svd(turb,compute_uv=False)
        subblocks.append(dict(**tag, turbine_sigma_max=s[0], turbine_sigma_min=s[-1],
                              turbine_condition=s[0]/max(s[-1],1e-300), log10_scaled_condition=np.log10(np.linalg.cond(
                                  get(table,"r_z_scaled",STATES,STATES)))))
        rest = np.flatnonzero(np.arange(len(STATES)) != HP_INDEX)
        group_x, coupling = rz[np.ix_(rest,rest)], rz[HP_INDEX,rest]
        u_theta = -np.linalg.solve(group_x,rt[rest])
        u_nc = -np.linalg.solve(group_x,rz[rest,HP_INDEX])
        relax = -coupling @ u_theta
        k_h = rz[HP_INDEX,HP_INDEX] + coupling @ u_nc
        hp = -(rt[HP_INDEX]-relax)/k_h
        closed = get(table,"closed_z",STATES)[HP_INDEX]
        hz, direct = get(table,"h_z",KEYS,STATES), get(table,"direct",KEYS)
        rate_fixed = direct+hz[:,rest]@u_theta
        rate_via = np.outer(hz[:,HP_INDEX]+hz[:,rest]@u_nc,hp)
        values = scale_for(row)[:,None]
        sums = get(table,"sum",KEYS)
        np.testing.assert_allclose((rate_fixed+rate_via)/values,sums/values,atol=2e-8,rtol=0.)
        for k,output in enumerate(KEYS):
            for j,axis in enumerate(AXES):
                fixed_nc.append(dict(**tag,output=output,axis=axis,physical_Nc_fixed=rate_fixed[k,j]/values[k,0],
                                     response_via_Nc=rate_via[k,j]/values[k,0],
                                     fully_coupled=sums[k,j]/values[k,0]))
        for j,axis in enumerate(AXES):
            closure.append(dict(**tag,axis=axis,raw_fixed_states_HP_forcing_hp=rt[HP_INDEX,j],
                                adjustment_through_other_closures_hp=-relax[j],effective_HP_forcing_hp=rt[HP_INDEX,j]-relax[j],
                                K_HP_hp_per_rpm=k_h,Nc_reduced_rpm_per_factor=hp[j],
                                Nc_closed_rpm_per_factor=closed[j],
                                HP_map_err=abs(hp[j]-get(table,"dz",STATES)[HP_INDEX,j])))
    return [pd.DataFrame(c) for c in (checks,terms,closure,maprows,subblocks,fixed_nc)]


def information(states, fd, direct):
    references = states.query("center=='nominal'").set_index("point")
    points = list(references.index)
    related = fd.query("center=='nominal' and step==.001 and source=='archive' and output in @SENSORS")
    assert related.point.nunique()==len(points)
    theoretical, physical = [], []
    archive_noise = pd.read_csv(WORK/"b2_noise_identifiability"/"noise_scenarios.csv").set_index("name")
    for mode in ("central","decrease_side","increase_side","closed_analytic"):
        source = direct.query("center=='nominal' and output in @SENSORS") if mode=="closed_analytic" else related
        axis = "factor" if mode=="closed_analytic" else "axis"
        column = "normalized_closed_auto" if mode=="closed_analytic" else mode
        mats = {k: b.pivot(index="output",columns=axis,values=column).loc[SENSORS,list(AXES)].to_numpy()
                for k,b in source.groupby("point")}
        mats = {k:a for k,a in mats.items() if np.isfinite(a).all()}
        for key, values in mats.items():
            sv = np.linalg.svd(values,compute_uv=False)
            cos = np.dot(*values.T)/np.prod(np.linalg.norm(values,axis=0))
            physical.append(dict(point=key,branch=mode,norm_eff=np.linalg.norm(values[:,0]),
                                 norm_flow=np.linalg.norm(values[:,1]),angle_deg=np.degrees(np.arccos(np.clip(cos,-1,1))),
                                 sigma_max=sv[0],sigma_min=sv[-1],cond=sv[0]/sv[-1],
                                 Nc_change_eff_minus_1pct=-values[NC,0],
                                 Nc_change_flow_minus_1pct=-values[NC,1]))
        banks = [(p,[p]) for p in points if p in mats]
        if len(mats)==9:
            banks += [("all_9",points)]
        if "REF" in mats:
            banks += [("REF_x9",["REF"]*9)]
        for name, covariate in product(banks,NORMS):
            label, bank = name
            cov = noise_cov(archive_noise.loc[covariate])
            full = np.stack([mats[p]*.01 for p in bank])
            metrics = {}
            for case in ("known","free_offset","noNc"):
                active = np.array([j for j in range(len(SENSORS)) if j!=NC or case!="noNc"])
                whiten = np.linalg.solve(np.linalg.cholesky(cov[np.ix_(active,active)]),np.eye(len(active)))
                a = (whiten @ full[:,active,:]).reshape(-1,2)
                offset = np.tile(whiten@((active==NC)*.001),len(bank))
                ref = geometry(a,offset,"known")
                g = geometry(a,offset,"free_offset" if case=="free_offset" else "known")
                fields = dict(point=label,branch=mode,covariance=covariate,config=case,n_points=len(bank),
                              **design_fields(g),**information_fields(g,ref),**noise_fields(g,ref,np.array([.01,.01])))
                theoretical.append(fields)
                metrics[case] = g.info
            if len(bank)==1:
                np.testing.assert_allclose(metrics["free_offset"],metrics["noNc"],rtol=1e-8,atol=1e-8)
    return pd.DataFrame(physical),pd.DataFrame(theoretical)


def finite_amplitude_nc():
    phase1 = pd.read_csv(PHASE1/"simulation_runs.csv")
    v52a = pd.read_csv(PHASE52A/"targeted_pycycle_runs.csv")
    base = phase1.query("valid and phase=='nominal'").set_index("point").Nc_rpm
    cases = phase1.query("valid and point!='REF' and phase=='degradation'").assign(origin="phase1")
    ref = v52a.query("valid and phase!='nominal'").assign(origin="phase52a")
    table = pd.concat([cases,ref])[["point","origin","factor_eff","factor_flow","Nc_rpm","HP_shaft_power_balance_hp"]]
    table["nominal_Nc_rpm"] = table.point.map(base)
    table["Nc_change_pct"] = 100*(table.Nc_rpm/table.nominal_Nc_rpm-1)
    return table


def main(raw_dir,out):
    states, jac, residuals, closed, fixed_fd, gate = source_tables(raw_dir)
    direct, auto = compare_totals(states,jac)
    closed_summary, fd_summary = central_tables(states,closed,direct)
    mapcheck, power, shaft, slopes, subblocks, fixed_nc = map_account(states,jac,closed_summary)
    physical, diagnostic = information(states,closed_summary,direct)
    names = {
        "operating_states":states,"closure_blocks":jac,"closure_scaling":residuals,"analytic_gate":gate,
        "turbine_subblock":subblocks,"fixed_nc_physics":fixed_nc,
        "closed_fd_endpoints":closed,"prescribed_fd":fixed_fd,"direct_and_coupled":direct,
        "auto_reconciliation":auto,"total_finite_differences":closed_summary,"step_checks":fd_summary,
        "component_map_checks":mapcheck,"analytic_map_slopes":slopes,"power_contributions":power,
        "shaft_schur_complement":shaft,"physical_separability":physical,"weighted_information":diagnostic,
        "controlled_amplitude_nc":finite_amplitude_nc()
    }
    for label, frame in names.items():
        frame.to_csv(out/f"{label}.csv",index=False)
    files = [PHASE1/"simulation_runs.csv",PHASE1/"reference_runs.csv",PHASE52A/"targeted_pycycle_runs.csv",
             WORK/"b2_noise_identifiability"/"noise_scenarios.csv"]
    info = {}
    for path in files:
        with path.open("rb") as f:
            info[str(path.relative_to(WORK))]=file_digest(f,"sha256").hexdigest()
    (out/"archive_sha256.json").write_text(json.dumps(info,indent=2)+"\n")
    print(f"Summarized {len(states)} centers, {len(closed)} new closed endpoints and {len(fixed_fd)} prescribed comparisons.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    cli.add_argument("--raw",type=Path,default=HERE/"run_phase53")
    args=cli.parse_args()
    main(args.raw,args.out)
