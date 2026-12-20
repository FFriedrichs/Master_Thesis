"""Audit the archived pilot with no new engine calls. Assertions must be enabled."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from assess import cases
from common import (
    BASE,
    CENTER,
    HERE,
    LABEL,
    POINTS3,
    SCALE,
    SENSORS,
    check_parent,
    jac_g,
    load,
    refs,
)
from inverse import information
from prepare import truth

close = np.testing.assert_allclose


def verify(root):
    res = root / "results"
    t, stats = cases(root)
    pd.testing.assert_frame_equal(
        t.fillna({"issue": "", "cells_req": "", "cells_cap": ""}),
        load(res / "cases.csv").fillna({"issue": "", "cells_req": "", "cells_cap": ""}),
        check_dtype=False,
    )
    archived = json.loads((res / "verification.json").read_text())
    for k, v in stats.items():
        assert archived[k] == v
    d = load(res / "fits.csv")
    obs = load(res / "observations.csv")
    assert len(d) == 42 and d.case.is_unique and d.ok.all() and len(obs) == 9
    assert len(t) == 42 and not t.B.eq("open").any()
    assert t.fuel_pair.equals(t.A.eq("feasible") & t.B.eq("feasible"))
    assert t.D_q.notna().equals(t.fuel_pair)
    for k in ["q", "MT", "MF"]:
        close(t["D_" + k] - t["L_" + k], t["R_" + k], atol=1e-14, equal_nan=True)
        close(
            t["nonlinear_" + k] - t["forecast_" + k], t["center_R_" + k], atol=1e-12, equal_nan=True
        )
    fd = load(res / "derivatives.csv")
    assert fd.passed.all() and len(fd) == 42
    for p in POINTS3:
        c, table = refs(p)
        ref = table.loc[LABEL[p]]
        y0 = ref[SENSORS].to_numpy(float)
        H = load(root / "raw" / f"totals_{p}.csv").set_index("channel").loc[SENSORS].to_numpy()
        r, y = truth(p)
        close([r.eff, r.flow], CENTER + 0.001 * np.array([c.te, c.tw]), atol=1e-15, rtol=0)
        trials = load(root / "raw" / f"engine_{p}.csv")
        assert trials.loc[~trials.valid, "error"].notna().all()
        final = trials[trials.valid & ~trials.case.str.endswith("_half")]
        assert len(final) == 28 and not final.duplicated(["case", "mode"]).any()
        for mode, base in [("Fn", ref), ("T4", table.loc["cap"])]:
            g = final[final["mode"] == mode]
            assert len(g) == 14
            for key in ["Nc_rpm", "W", "T4_degR"]:
                assert abs(g[key] / base[key] - 1).max() <= 0.10
            if mode == "T4":
                assert g.cmd_R.eq(2857.0).all()
        if c.status == "active":
            B = jac_g(c) * SCALE
            assert np.max(abs(B[2] - c.lever_lbf_K * B[1])) / (SCALE * c.goal) < 1e-5
        o = obs[obs.point == p].set_index("group")
        close(o.loc["clean", SENSORS].to_numpy(float), y)
        mid = y.copy()
        mid[5] *= 1.002
        close(o.loc[["plus", "minus"], SENSORS].mean().to_numpy(float), mid, rtol=1e-14)
        close(o.loc[["plus", "minus"], "cal"].mean(), 0.002)
        for z in d[d.point == p].itertuples():
            n = z.channels
            yhat = y0 + H @ ([z.eff, z.flow] - CENTER)
            yhat[5] *= 1 + z.gain
            dy = (yhat - o.loc[z.group, SENSORS].to_numpy(float)) / (1e-4 * y0)
            loss = dy[:n] @ dy[:n]
            if z.method != "free":
                close(z.reading, o.loc[z.group, "cal"] + 0.0005 * (z.method == "stress"))
                loss += ((z.gain - z.reading) / 1e-4) ** 2
            else:
                assert np.isnan(z.reading)
            close(loss, z.loss, atol=1e-9, rtol=1e-9)
            assert abs(z.loss - z.profile_loss) <= 1e-7 * (1 + min(z.loss, z.profile_loss))
        for n in (6, 7):
            assert set(
                d[(d.point == p) & (d.channels == n)].groupby(["group", "method"]).groups
            ) == {
                ("clean", "free"),
                ("clean", "cal"),
                ("plus", "free"),
                ("plus", "cal"),
                ("plus", "stress"),
                ("minus", "free"),
                ("minus", "cal"),
            }
    geom = load(res / "geometry.csv")
    assert len(geom) == 36
    close(geom.alpha**2 + geom.tangent_alignment**2, 1, atol=1e-12)
    info = load(res / "information.csv")
    assert len(info) == 12 and info.full.all() and info.unique.all()
    # Analytic negative control. A free gain exactly obscures one column.
    meta, K, k = information(np.eye(2), np.array([1.0, 0.0]), 0.0)
    assert not meta["full"] and K is None and k is None
    assert information(np.eye(2), np.array([1.0, 0.0]), 1.0)[0]["full"]
    assert not information(np.eye(2), np.zeros(2), 0.0)[0]["unique"]
    print(
        "Verified paired observations, independent loss, rank controls, physical gates and outputs."
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=HERE)
    cli.add_argument("--parent", action="store_true")
    args = cli.parse_args()
    if args.parent:
        check_parent(BASE, BASE / "results", False)
    verify(args.root)
