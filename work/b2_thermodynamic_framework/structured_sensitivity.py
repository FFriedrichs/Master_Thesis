"""Analytic pyCycle chain and descriptive fold-local DS05 chain comparisons."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np
import pandas as pd

from development import HERE, WORK, VIRTUAL, read, fixed_choices
from common import ENGINES, NC, SENSORS, crossfit_reference
from response import AffineResponse
from thermo import log_chain

Q_PY = ["hpc_Tt_in_degR", "hpc_Pt_in_psia", "hpc_W_in_lbm_s", "hpc_eff", "hpc_PR"]
Y_PY = ["T30_degR", "Pt30_psia", "hpc_Wc_lbm_s", "HPC_shaft_power_hp", "HPC_specific_work_kJ_kg"]
CHANGE_SIGNALS = ["hpc_eff", "hpc_Wc_lbm_s", "hpc_W_in_lbm_s", "hpc_PR", "HPC_specific_work_kJ_kg",
                  "HPC_shaft_power_hp", "Nc_rpm", "T48_degR", "Wf_lbm_s", "T4_degR"]
HPT = ["HPT_power_hp", "HPT_torque_ft_lbf", "HPC_torque_ft_lbf", "HPT_PR", "HPT_in_W_lbm_s",
       "HPT_out_W_lbm_s", "HPT_delta_h_Btu_lbm", "Fn_lbf", "HP_shaft_power_balance_hp"]
CASE_LABELS = {"eff": "eff_only", "flow": "flow_only", "both": "combined"}


def augment(frame):
    frame["HPC_specific_work_kJ_kg"] = (frame.HPC_shaft_power_hp / frame.hpc_W_in_lbm_s) * 745.699871582/.45359237/1e3
    return frame


def process_pycycle(out):
    phase1 = WORK / "b2_operating_identifiability"
    independent = WORK / "b2_nonlinear_inverse" / "surrogate_validation_runs.csv"
    a = augment(pd.read_csv(phase1 / "simulation_runs.csv"))
    v = augment(pd.read_csv(independent))
    t = augment(pd.read_csv(out / "targeted_pycycle_runs.csv"))
    t["HPT_delta_h_Btu_lbm"] = t.HPT_in_h_Btu_lbm - t.HPT_out_h_Btu_lbm
    assert t.valid.all()
    deriv, changes, audits = [], [], []
    for point, frame in a.groupby("point"):
        nominal = frame.query("phase=='nominal' and valid").iloc[0]
        step_rows = frame.query("phase=='step' and valid and step==.001")
        for axis in ("eff", "flow"):
            pair = step_rows.loc[step_rows.axis == axis].sort_values("direction")
            assert len(pair) == 2 and list(pair.direction) == [-1., 1.]
            q = np.log(pair[Q_PY].to_numpy())
            j_q = (q[1] - q[0]) / .002
            j_chain = log_chain(np.log(nominal[Q_PY].to_numpy(dtype=float)), j_q)
            direct = np.diff(np.log(pair[Y_PY].to_numpy()), axis=0).ravel() / .002
            for key, chain, full in zip(Y_PY, j_chain, direct):
                deriv.append(dict(point=point, axis=axis, output=key, chain=chain, full=full,
                                  abs_error=abs(chain-full),
                                  relative_pct=100*abs(chain-full)/max(abs(full), 1e-12)))
        full = pd.concat([frame.loc[frame.phase.eq("degradation")],
                          v.loc[v.point.eq(point)]], ignore_index=True)
        for group, mask in (("eff_only", full.factor_eff.lt(1) & full.factor_flow.eq(1)),
                            ("flow_only", full.factor_eff.eq(1) & full.factor_flow.lt(1)),
                            ("combined", full.factor_eff.lt(1) & full.factor_flow.lt(1))):
            for row in full.loc[mask & full.valid].to_dict("records"):
                for key in CHANGE_SIGNALS:
                    changes.append(dict(point=point, kind=group, source="phase1" if row["phase"]=="degradation" else "phase3",
                                        factor_eff=row["factor_eff"], factor_flow=row["factor_flow"],
                                        output=key, nominal=nominal[key], case=row[key],
                                        relative_pct=100*(row[key] / nominal[key] - 1)))
        audits.append(dict(point=point, nominal=int(nominal.valid), central_rows=len(step_rows),
                           archive1_valid=int(full.phase.eq("degradation").mul(full.valid).sum()),
                           archive3_valid=int(full.phase.eq("phase3").mul(full.valid).sum()),
                           invalid=int((~full.valid).sum())))
    base = t.loc[t.phase == "nominal"].iloc[0]
    for row in t.loc[t.phase != "nominal"].to_dict("records"):
        for key in CHANGE_SIGNALS + HPT:
            changes.append(dict(point="REF", kind=row["phase"], source="phase52a",
                                factor_eff=row["factor_eff"], factor_flow=row["factor_flow"], output=key,
                                nominal=base[key], case=row[key],
                                relative_pct=(100*(row[key] / base[key]-1)
                                              if key != "HP_shaft_power_balance_hp" else np.nan)))
    pd.DataFrame(deriv).to_csv(out / "pycycle_chain.csv", index=False)
    pd.DataFrame(changes).to_csv(out / "pycycle_controlled_changes.csv", index=False)
    pd.DataFrame(audits).to_csv(out / "pycycle_archive_audit.csv", index=False)
    with independent.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def empirical_chain(source, out):
    ids, w, raw, target, virtual, _, _, _ = read(source)
    raw = np.column_stack((raw, virtual[list(VIRTUAL)]))
    choices = fixed_choices(ids)
    groups, cycles = ids.engine.to_numpy(), ids.cycle.to_numpy()
    errors, gradients, representation, collinearity = [], [], [], []
    for engine in ENGINES:
        train, held = np.flatnonzero(groups != engine), np.flatnonzero(groups == engine)
        tr, vo = crossfit_reference(w, raw, groups, cycles, train, held)
        m = len(SENSORS)
        r_tr, q_tr = tr[:, :m], tr[:, m:]
        r_held, q_held = vo[:, :m], vo[:, m:]
        z_train, z_held = target[train], target[held]
        w_train, w_held = w[train], w[held]
        health_scale = z_train.std(axis=0)
        sensor_scale = r_tr.std(axis=0)
        q_from_z = AffineResponse.train(w_train, z_train, q_tr)
        y_direct = AffineResponse.train(w_train, z_train, r_tr)
        y_from_q = AffineResponse.train(w_train, q_tr, r_tr)
        y_from_qz = AffineResponse.train(w_train, np.column_stack((q_tr, z_train)), r_tr)
        q_fit = q_from_z.predict(w_held, z_held)
        maps = dict(health_only=y_direct.predict(w_held, z_held),
                    virtual_observed=y_from_q.predict(w_held, q_held),
                    mediated_health=y_from_q.predict(w_held, q_fit),
                    virtual_observed_and_health=y_from_qz.predict(w_held, np.column_stack((q_held, z_held))),
                    mediated_plus_direct=y_from_qz.predict(w_held, np.column_stack((q_fit, z_held))))
        jac_q = q_from_z.native_sensitivity(w_held)
        joint = y_from_qz.native_sensitivity(w_held)
        direct = joint[..., len(VIRTUAL):]
        jacobians = dict(health_only=y_direct.native_sensitivity(w_held),
                         mediated_health=y_from_q.native_sensitivity(w_held) @ jac_q,
                         mediated_partial_joint=joint[..., :len(VIRTUAL)] @ jac_q,
                         direct_partial_joint=direct,
                         mediated_plus_direct=joint[..., :len(VIRTUAL)] @ jac_q + direct)
        # Standardized log-free local Jacobians, in sensor SD per one training target SD.
        jacobians = {k: j*health_scale/sensor_scale[None, :, None] for k, j in jacobians.items()}
        for view, sensors in (("full", np.arange(m)), ("without_Nc", np.flatnonzero(np.arange(m) != NC))):
            recover = AffineResponse.train(w_train, r_tr[:, sensors], q_tr)
            reconstructed = recover.predict(w_held, r_held[:, sensors])
            q_sd = q_tr.std(axis=0)
            for name, rmse in zip(VIRTUAL, np.sqrt(np.mean(((reconstructed-q_held) / q_sd)**2, axis=0))):
                representation.append(dict(engine=int(engine), view=view, state=name, test_rmse_train_sd=rmse))
        matrix = np.column_stack((q_tr, z_train))
        corr = np.corrcoef(matrix, rowvar=False)
        for j, state in enumerate(VIRTUAL):
            for k, axis in enumerate(("eff", "flow")):
                collinearity.append(dict(engine=int(engine), state=state, target=axis, train_rho=corr[j, len(VIRTUAL)+k]))
        for budget in (8, 64):
            selected = (np.concatenate([indices for key, indices in choices.items() if key[0] == engine])
                        if budget == 8 else held)
            rows = np.searchsorted(held, selected)
            assert np.isin(selected, held).all()
            for model, p in maps.items():
                rmse = np.sqrt(np.mean(((p[rows]-r_held[rows]) / sensor_scale)**2, axis=0))
                errors.extend(dict(engine=int(engine), budget=budget, model=model, sensor=s, rmse_train_sd=e)
                              for s, e in zip(SENSORS, rmse))
            base = jacobians["health_only"][rows]
            for model, derivative in jacobians.items():
                rep = derivative[rows]
                for k, axis in enumerate(("eff", "flow")):
                    denom = np.linalg.norm(base[..., k])
                    ang = np.sum(base[..., k]*rep[..., k])/max(denom*np.linalg.norm(rep[..., k]), 1e-16)
                    drift = np.linalg.norm(base[..., k]-rep[..., k])/max(denom, 1e-16)
                    gradients.append(dict(engine=int(engine), budget=budget, model=model, target=axis,
                                          cosine=ang, relative_difference=drift))
    pd.DataFrame(errors).to_csv(out / "empirical_forward_scores.csv", index=False)
    pd.DataFrame(gradients).to_csv(out / "empirical_chain_gradients.csv", index=False)
    pd.DataFrame(representation).to_csv(out / "virtual_recoverability.csv", index=False)
    pd.DataFrame(collinearity).to_csv(out / "empirical_collinearity.csv", index=False)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--h5", type=Path, required=True)
    cli.add_argument("--out", type=Path, default=HERE)
    args = cli.parse_args()
    digest = process_pycycle(args.out)
    (args.out / "pycycle_input_sha256.json").write_text(json.dumps({"surrogate_validation_runs.csv": digest}, indent=2) + "\n")
    empirical_chain(args.h5, args.out)
