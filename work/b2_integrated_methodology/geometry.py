"""Diagnostic modes at each common reference. No outcome enters the inversion."""

import argparse
from pathlib import Path

import numpy as np

from common import HERE, OUTPUT, POINTS3, SCALE, SENSORS, jac_g, refs, save
from inverse import SB, SD_CAL, design, information
from prepare import derivatives


def run(root):
    modes, geometry, operators = [], [], []
    for p in POINTS3:
        c, _ = refs(p)
        B = jac_g(c) * SCALE
        _, y0, h = derivatives(root, p)
        for n in (6, 7):
            A, v, _, _ = design(y0[:n], h[:n])
            for method, prec in [("free", 0.0), ("cal", (SB / SD_CAL) ** 2)]:
                tag = {"point": p, "channels": n, "method": method}
                meta, K, k = information(A, v, prec)
                modes.append(dict(**tag, **meta))
                if not meta["full"]:
                    continue
                F = np.array([[meta["F11"], meta["F12"]], [meta["F12"], meta["F22"]]])
                if not prec:
                    F0 = F
                    np.testing.assert_allclose(
                        F, np.delete(A, 5, 0).T @ np.delete(A, 5, 0), atol=1e-10
                    )
                else:
                    assert np.linalg.eigvalsh(F - F0).min() >= -1e-9
                for name, col in zip(
                    SENSORS[:n] + ["scaled_cal"], np.column_stack([K, k]).T, strict=True
                ):
                    operators.append(
                        dict(
                            **tag,
                            input=name,
                            phi_e=col[0],
                            phi_f=col[1],
                            **dict(zip(OUTPUT, B @ col, strict=True)),
                        )
                    )
                if not meta["unique"]:
                    continue
                w = np.array([meta["weak_e"], meta["weak_f"]])
                s = np.array([meta["strong_e"], meta["strong_f"]])
                for name, row in zip(OUTPUT, B, strict=True):
                    norm = np.linalg.norm(row)
                    unit = row / norm if norm else np.full(2, np.nan)
                    tangent = np.array([-unit[1], unit[0]])
                    dw, ds = abs(row @ w), abs(row @ s)
                    rw = dw / np.sqrt(meta["lambda_w"])
                    rs = ds / np.sqrt(meta["lambda_s"])
                    np.testing.assert_allclose(
                        rw**2 + rs**2, row @ np.linalg.solve(F, row), rtol=1e-8
                    )
                    geometry.append(
                        dict(
                            **tag,
                            output=name,
                            b_e=row[0],
                            b_f=row[1],
                            unit_e=unit[0],
                            unit_f=unit[1],
                            alpha=abs(unit @ w),
                            tangent_alignment=abs(tangent @ w),
                            weak=dw,
                            strong=ds,
                            R_w=rw,
                            R_s=rs,
                            formal_sd=np.hypot(rw, rs),
                        )
                    )
    for name, rows in [("information", modes), ("geometry", geometry), ("operators", operators)]:
        save(rows, root / "results" / f"{name}.csv")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=HERE)
    run(cli.parse_args().root)
