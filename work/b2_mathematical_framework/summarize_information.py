"""Small tables of operating-point and held-flight median information diagnostics."""
import argparse
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent


def summarize(out):
    columns = ["source", "point", "budget", "sensor_set", "covariance", "regime", "design", "mode", "rank_health",
               "rank_extended", "sigma_h2", "condition_health"]
    common = columns[:8] + ["engine", "cycle"]
    sens = pd.read_csv(out/"sensitivity_analysis.csv", usecols=columns+["engine","cycle"])
    info = pd.read_csv(out/"effective_information.csv", usecols=common+[
        "eff_fraction","flow_fraction","min_eig_fraction","trace_fraction"])
    noise = pd.read_csv(out/"noise_amplification.csv", usecols=common+[
        "sd_eff","sd_flow","sd_flow_multiplier","corr_errors"])
    base = sens.merge(info,on=common,validate="one_to_one").merge(noise,on=common,validate="one_to_one")
    columns = ["source","budget","sensor_set","covariance","regime","design","mode"]
    base["operating_point"] = base["point"].where(base.source.eq("pyCycle"),"DS05 held flights")
    base.groupby(columns+["operating_point"],as_index=False).agg(
        n_designs=("point","size"), min_health_rank=("rank_health","min"),
        min_extended_rank=("rank_extended","min"), median_sigma_h2=("sigma_h2","median"),
        median_condition=("condition_health","median"), median_eff_fraction=("eff_fraction","median"),
        median_flow_fraction=("flow_fraction","median"), median_min_eig_fraction=("min_eig_fraction","median"),
        median_trace_fraction=("trace_fraction","median"), median_sd_eff=("sd_eff","median"),
        median_sd_flow=("sd_flow","median"), median_sd_flow_multiplier=("sd_flow_multiplier","median"),
        median_health_error_correlation=("corr_errors","median")).to_csv(out/"information_summary.csv",index=False)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    summarize(cli.parse_args().out)
