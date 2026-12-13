"""Generate German publication figures for the calibration requirements experiment."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from calibration import HERE
from run_phase55a import SDS

TICKS = np.array(SDS)
COLORS = {'inverse': '#176974', 'forest': '#815293', 'base': '#4D5868', 'oracle': '#BD7441',
          '8': '#21678D', '64': '#A85938', 'bias_low': '#316C9D', 'bias_high': '#A94D36'}


def save(fig, folder, name):
    fig.savefig(folder / f'{name}.pdf', bbox_inches='tight')
    fig.savefig(folder / f'{name}.png', dpi=300, bbox_inches='tight')
    plt.close(fig)


def log_axis(axis):
    axis.set_xscale('log')
    axis.set_xticks(TICKS, [f'{v:g}'.replace('.', ',') for v in TICKS])
    axis.set_xlabel('SD der Nc-Kalibrierbeobachtung [%]')
    axis.grid(axis='y', alpha=.2)


def main(results, figures):
    figures.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                         'pdf.fonttype': 42, 'figure.dpi': 130})
    info = pd.read_csv(results / 'calibration_information_curves.csv').query('covariance == "A"')
    metrics = pd.read_csv(results / 'calibration_health_metrics.csv').query(
        'aggregation == "macro" and stratum == "all" and target == "flow"')
    gain = pd.read_csv(results / 'gain_metrics.csv', dtype={'engine': str}).query('engine == "macro"')

    fig, axes = plt.subplots(1, 3, figsize=(12, 3.9), layout='constrained')
    for budget in (8, 64):
        data = info.query('budget == @budget and 0 < cal_sd_pct < 1').sort_values('cal_sd_pct')
        style = dict(marker='o', ms=4, color=COLORS[str(budget)], label=f'{budget} Punkte')
        axes[0].plot(data.cal_sd_pct, data.share_flights_recovering_target * 100, **style)
        axes[1].plot(data.cal_sd_pct, data.flow_formal_sd_pp_median, **style)
        axes[2].plot(data.cal_sd_pct, data.weak_amplification_median, **style)
    axes[0].axhline(80, color=COLORS['base'], ls=':', lw=1.1, label='80 % der Flüge')
    axes[0].set(ylabel='Flüge mit ≥80 % Rückgewinnung [%]', title='Verlorene Gain-Information')
    axes[1].set(ylabel='Formale Flow-SD [pp]', title='Median über die Flüge')
    axes[2].set(ylabel='Verstärkung der schwachen Richtung', title='Median über die Flüge')
    for axis in axes:
        log_axis(axis)
    axes[0].legend(frameon=False, fontsize=9)
    save(fig, figures, 'kalibrierung_information')

    fig, axes = plt.subplots(2, 2, figsize=(10.8, 6.8), layout='constrained')
    for budget, row in zip((8, 64), axes):
        for level, axis in zip((.5, 0.), row):
            data = metrics.query('budget == @budget and gain_sd_pct == @level and cal_bias_pct == 0.')
            for method, covariance, label, color in (
                ('J2_cal','A','Kalibrierte Inversion', COLORS['inverse']),
                ('R_cal','none','Kalibrierter Random Forest', COLORS['forest']),
                ('J2_cal','B','Inversion mit bedingter Kovarianz B', '#5899A5')):
                block = data.query('method == @method and covariance == @covariance').sort_values('cal_sd_pct')
                axis.plot(block.cal_sd_pct, block.mae_pp, marker='o' if covariance != 'B' else None,
                          ms=4, color=color, ls='--' if covariance == 'B' else '-', label=label)
            for method, covariance, label, color in (
                ('J2_oracle','A','Oracle mit wahrem Gain', COLORS['oracle']),
                ('R_noNc','none','Random Forest ohne Nc', COLORS['base'])):
                y = data.query('method == @method and covariance == @covariance').mae_pp.iloc[0]
                axis.axhline(y, color=color, lw=1.15, ls=':', label=label)
            log_axis(axis)
            axis.set(ylabel='Flow-MAE [pp]', title=f'{budget} Punkte · ' +
                     ('Gain-Streuung 0,5 %' if level else 'saubere Sensorik'))
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc='outside upper center', ncol=3, frameon=False, fontsize=9)
    save(fig, figures, 'kalibrierung_flow_fehler')

    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.9), layout='constrained')
    for bias, color, label in ((-.05, COLORS['bias_low'], 'Bias −0,05 pp'),
                               (0., COLORS['base'], 'Ohne Bias'),(.05, COLORS['bias_high'], 'Bias +0,05 pp')):
        for axis, source, value, ylabel in (
            (axes[0], metrics, 'bias_pp', 'Flow-Bias [pp]'),
            (axes[1], gain, 'bias_gain_pp', 'Bias des geschätzten Gains [pp]')):
            q = source.query('budget == 8 and gain_sd_pct == .5 and method == "J2_cal" and covariance == "A" '
                             'and cal_bias_pct == @bias and cal_sd_pct in [.01,.05,.1]').sort_values('cal_sd_pct')
            axis.plot(q.cal_sd_pct, q[value], marker='o', color=color, label=label)
            axis.axhline(0., color='#B0B0B0', lw=.6)
            axis.set_ylabel(ylabel)
            axis.set_xticks([.01,.05,.1], ['0,01','0,05','0,1'])
            axis.set_xlabel('SD der Nc-Kalibrierbeobachtung [%]')
            axis.grid(axis='y', alpha=.2)
    fig.legend(*axes[0].get_legend_handles_labels(), loc='outside upper center', ncol=3, frameon=False, fontsize=9)
    save(fig, figures, 'kalibrierung_systematischer_fehler')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--results', type=Path, default=HERE / 'results')
    cli.add_argument('--out', type=Path, default=HERE / 'figures')
    args = cli.parse_args()
    main(args.results, args.out)
