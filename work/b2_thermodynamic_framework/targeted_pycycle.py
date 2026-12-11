"""Measure four fixed-boundary HBTF cases with extra high-spool outputs."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "b2_operating_identifiability"))
import run_operating_identifiability as operating

EXTRA = {
    "HPT_power_hp": ("hpt.power", "hp"),
    "HPT_torque_ft_lbf": ("hpt.trq", "ft*lbf"),
    "HPC_torque_ft_lbf": ("hpc.trq", "ft*lbf"),
    "HPT_in_h_Btu_lbm": ("hpt.Fl_I:tot:h", "Btu/lbm"),
    "HPT_out_h_Btu_lbm": ("hpt.Fl_O:tot:h", "Btu/lbm"),
    "HPT_in_W_lbm_s": ("hpt.Fl_I:stat:W", "lbm/s"),
    "HPT_out_W_lbm_s": ("hpt.Fl_O:stat:W", "lbm/s"),
    "HPT_PR": ("hpt.PR", None),
}


def persist(out, rows):
    temporary = out.with_suffix(".tmp")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with temporary.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(out)


def run(repo, out):
    ref = operating.ref
    prob = operating.setup(repo)
    operating.set_boundary(prob, operating.BASE)
    axes = operating.map_axes(prob)
    outputs = prob.model.get_nonlinear_vectors()[1]
    cases = {"nominal": (1., 1.), "eff_only": (.99, 1.), "flow_only": (1., .99),
             "combined": (.99, .99)}
    rows = []
    try:
        archived = operating.read_csv(HERE.parent / "b2_operating_identifiability" / "reference_runs.csv")[0]
        for case, factors in cases.items():
            if rows:
                outputs.set_val(nominal)
            row = operating.simulate(prob, operating.BASE, factors, case, axes)
            if row["valid"]:
                row.update({name: ref.value(prob, f"{operating.POINT}.{key}", unit)
                            for name, (key, unit) in EXTRA.items()})
                if case == "nominal":
                    nominal = outputs.asarray(copy=True)
                    np.testing.assert_allclose(operating.signal_vector(row),
                                               operating.signal_vector(archived), rtol=1e-9, atol=1e-9)
                else:
                    operating.check_design(row, rows[0])
            rows.append(row)
            persist(out, rows)
            if not row["valid"] and case == "nominal":
                raise RuntimeError("The archived nominal operating point did not replay.")
    finally:
        prob.cleanup()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--repo", type=Path, required=True)
    cli.add_argument("--out", type=Path, default=HERE / "targeted_pycycle_runs.csv")
    args = cli.parse_args()
    run(args.repo, args.out)
