"""Independent checks on the archived numerical experiment, without OpenMDAO."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def verify(raw, results):
    def read(key):
        return pd.concat(
            [pd.read_csv(raw / f"{key}_{g}.csv", float_precision="round_trip") for g in "AB"],
            ignore_index=True,
        )

    s = read("states")
    b = read("blocks")
    v = pd.read_csv(results / "verification.csv").set_index("point")
    sm = pd.read_csv(results / "sensitivity_matrix.csv")
    dx = pd.read_csv(results / "derivative_checks.csv")
    assert len(s) == 234 and s.valid.all() and s.converged.all()
    assert s.groupby(["point", "mode"]).case.nunique().tolist() == [12, 14] * 9
    assert len(sm) == 81 and len(dx) == 9 * 2 * 2 * 23
    assert set(v.index[v.approved]) == set(s.point) - {"REF", "REISE_M07", "STEIG_TIEF"}
    assert sm.loc[~sm.approved, ["scaled_eff", "scaled_flow"]].isna().all().all()
    assert s.filter(regex="_inside$").shape[1] == 15 and s.filter(regex="_inside$").all().all()
    assert s.filter(regex="_SMN$").min().min() > 0
    assert (s.filter(regex="_eta$").gt(0) & s.filter(regex="_eta$").le(1)).all().all()
    assert s.FAR.min() >= 1e-4 and s.W.between(10, 1000).all() and s.BPR.between(2, 10).all()
    assert s[["hp_Nmech", "lp_Nmech"]].min().min() >= 500
    assert (s.filter(regex="_residual_norm$") <= 1e-6).all().all()
    for col, tol in [
        ("HPC_energy_balance_Btu_s", 1e-5),
        ("net_mass_lbm_s", 1e-6),
        ("HPC_mass_balance_lbm_s", 1e-7),
        ("HP_shaft_power_balance_hp", 1e-4),
        ("LP_shaft_power_balance_hp", 1e-4),
        ("HP_components_hp", 0.002),
        ("LP_components_hp", 0.002),
    ]:
        assert s[col].abs().max() < tol
    # Burner receives the remaining mass after two further bld3 extractions.
    wf = s.FAR * s.hpc_W_in_lbm_s * (1 - 0.050708 - 0.020274 - 0.0445) * (1 - 0.067214 - 0.101256)
    np.testing.assert_allclose(s.Wf_lbm_s, wf, rtol=1e-8, atol=0.0)
    np.testing.assert_allclose(s.hpc_PR, s.Pt30_psia / s.hpc_Pt_in_psia, rtol=1e-8, atol=0.0)
    np.testing.assert_allclose(
        s.hpc_Wc_lbm_s,
        s.hpc_W_in_lbm_s * np.sqrt(s.hpc_Tt_in_degR / 518.67) * 14.695951 / s.hpc_Pt_in_psia,
        rtol=1e-8,
        atol=0.0,
    )
    np.testing.assert_allclose(s.TSFC_lbm_h_lbf, s.Wf_lbm_s * 3600 / s.Fn_lbf, atol=0.0, rtol=1e-10)
    conv = 5252.11 * 2 * np.pi / 33000
    np.testing.assert_allclose(
        (s.HPT_power_hp - s.HPC_shaft_power_hp) * conv - 250,
        s.HP_shaft_power_balance_hp,
        atol=1e-8,
        rtol=0.0,
    )
    fixed = s[s["mode"] == "T4"]
    thrust = s[s["mode"] == "Fn"]
    assert (fixed.cmd_R - fixed.T4_degR).abs().max() < 1e-6
    assert (thrust.Fn_lbf / thrust.required_lbf - 1).abs().max() < 1e-7
    assert np.allclose(s["fc.dTs"], 0)
    for name, g in s.groupby("point"):
        ref = g[(g["mode"] == "T4") & (g.case == "healthy")].iloc[0]
        assert max(g[k].nunique() for k in ["fc.MN", "fc.alt", "required_lbf"]) == 1
        assert np.isclose(ref.Fn_lbf, ref.required_lbf, atol=1e-6, rtol=0.0)
        for k in ["W", "Nc_rpm", "T4_degR"]:
            assert (g[k] / ref[k] - 1).abs().max() <= 0.10
        for k, axis in [("eff", "eff"), ("Wc", "flow")]:
            np.testing.assert_allclose(
                g["off_design_s_" + k] / g["design_s_" + k], g[axis], atol=1e-12, rtol=0.0
            )
        if not v.at[name, "approved"]:
            continue
        row = sm[sm.point == name].set_index("output")
        # Independent re-solve of the scaled blocks using QR (full rank).
        mat = b[b.point == name].iloc[:, 3:].to_numpy()
        q, r = np.linalg.qr(mat[:, :10])
        sol = np.linalg.solve(r, -q.T @ mat[:, 10:])
        np.testing.assert_allclose(
            sol[[9, 4]],
            row.loc[["T4_degR", "Nc_rpm"], ["scaled_eff", "scaled_flow"]],
            atol=1e-7,
            rtol=0.0,
        )
        z = g[g["mode"] == "Fn"].set_index("case")
        for axis in ["eff", "flow"]:
            col = row["scaled_" + axis].to_numpy()
            plus = z.loc[axis + "+0.00025", row.index].to_numpy(float)
            minus = z.loc[axis + "-0.00025", row.index].to_numpy(float)
            np.testing.assert_allclose(
                (plus - minus) / (0.0005 * row.nominal), col, rtol=0.01, atol=0.0005
            )
            np.testing.assert_allclose(col[1], col[2], atol=1e-8, rtol=0)
            np.testing.assert_allclose(
                row["dY_d_" + axis].iloc[3], row["dY_d_" + axis].iloc[4], atol=1e-5, rtol=0
            )
    print(
        "Verified",
        len(s),
        "states,",
        len(thrust),
        "thrust closures,",
        v.approved.sum(),
        "full matrices.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path, default=HERE / "raw")
    cli.add_argument("--results", type=Path, default=HERE / "results")
    args = cli.parse_args()
    verify(args.raw, args.results)
