"""Render publication figures from the version-controlled summary tables."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
METHODS = ['A_global', 'B_analytic', 'B_calibrated', 'C_learned']
LABELS = ['A · Global', 'B · Analytisch', 'B · Kalibriert', 'C · Gelernt']
COLORS = ['#475569', '#8A6833', '#47998A', '#3859A0']
TARGETS = {'eff': 'HPC Efficiency', 'flow': 'HPC Flow Capacity'}


def save(fig, out, stem):
    fig.savefig(out / f'{stem}.pdf')
    fig.savefig(out / f'{stem}.png', dpi=180)
    plt.close(fig)


def intervals(metrics, matched, out):
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout='constrained')
    for ax, (budget, target) in zip(axes.flat, ((8,'eff'), (8,'flow'), (64,'eff'), (64,'flow'))):
        subset = metrics.query('budget==@budget and target==@target').set_index('interval').loc[METHODS]
        equal = matched.query('scenario=="primary" and budget==@budget and target==@target')
        equal = equal.set_index('interval').loc[METHODS]
        for x, y, z, color, label in zip(subset.mean_width_pp, subset.coverage,
                equal.mean_width_at_matched_90_pp, COLORS, LABELS):
            ax.scatter(x, y, c=color, edgecolor='white', linewidth=.8, s=90, zorder=3, label=label)
            ax.scatter(z, .90, c='white', edgecolor=color, marker='D', s=32, linewidth=1.35, zorder=4)
        ax.axhline(.9, color='#334155', alpha=.5, linestyle=':')
        ax.set(title=f'{TARGETS[target]} · {budget} Punkte', xlabel='Mittlere Intervallbreite (Mod.-Pp.)',
               ylim=(.73, 1.025), ylabel='Empirische Abdeckung')
        ax.yaxis.set_major_formatter(PercentFormatter(1))
    axes[0,0].legend(frameon=False, loc='lower right', fontsize=8)
    fig.suptitle('Intervallbreite und Abdeckung im Primärszenario', weight='bold')
    fig.supxlabel('Kreis: gemessene OOF-Abdeckung · Raute: retrospektiv auf gemeinsame 90 % skaliert', size=9)
    save(fig, out, 'primar_abdeckung_breite')


def engines(metrics, out):
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True, layout='constrained')
    for ax, (budget, target) in zip(axes.flat, ((8,'eff'), (8,'flow'), (64,'eff'), (64,'flow'))):
        subset = metrics.query('budget==@budget and target==@target')
        pivot = subset.pivot(index='engine', columns='interval', values='coverage')
        engines = pivot.index.to_numpy(dtype=int)
        ax.vlines(engines, pivot.A_global, pivot.C_learned, color='#989DA8', linewidth=2)
        for method in ('A_global','C_learned'):
            j = METHODS.index(method)
            ax.scatter(engines, pivot[method], c=COLORS[j], edgecolor='white', linewidth=.6, s=65,
                       zorder=3, label=LABELS[j])
        ax.axhline(.90, color='#334155', alpha=.5, linestyle=':')
        ax.set(title=f'{TARGETS[target]} · {budget} Punkte', xticks=engines, ylim=(.78,1.025))
        ax.yaxis.set_major_formatter(PercentFormatter(1))
    axes[0,0].legend(frameon=False, loc='lower right', fontsize=9)
    fig.suptitle('OOF-Abdeckung je Triebwerk', weight='bold')
    fig.supxlabel('Ausgelassenes Development-Triebwerk')
    fig.supylabel('Empirische Abdeckung')
    save(fig, out, 'abdeckung_je_triebwerk')


def stress(metrics, risk, out):
    scenarios = ['clean','primary','sd_0025','sd_005','bias_minus','bias_plus','free_gain','missing_nc']
    labels = ['Sauberes Nc','Primär','Kal.-SD 0,025 %','Kal.-SD 0,05 %',
              'Bias −0,05 Pp.','Bias +0,05 Pp.','Freier Gain','Fehlendes Nc']
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout='constrained')
    for col, budget in enumerate((8,64)):
        ax = axes[0,col]
        subset = metrics.query('budget==@budget and target=="flow"')
        pivot = subset.pivot(index='scenario', columns='interval', values='coverage').loc[scenarios]
        x = np.arange(len(scenarios))
        for method in ('A_global','B_analytic','C_learned'):
            j = METHODS.index(method)
            ax.scatter(x+(j-1)*.17, pivot[method], c=COLORS[j], s=38, label=LABELS[j], zorder=3)
        ax.axhline(.9, color='#334155', alpha=.5, linestyle=':')
        ax.set(xticks=x, ylim=(0,1.05), title=f'Flow · {budget} Punkte · Regimewechsel')
        ax.set_xticklabels(labels, rotation=35, ha='right')
        ax.set_ylabel('Empirische Abdeckung')
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.legend(frameon=False, fontsize=8, loc='lower left')
        ax = axes[1,col]
        p = risk.query('target=="flow" and budget==@budget')
        for method, group in p.groupby('interval'):
            j = METHODS.index(method)
            ax.plot(group.retained_fraction, group.risk_mae_pp, marker='o', ms=3, c=COLORS[j], label=LABELS[j])
        ax.axhline(p.unselected_all_mae_pp.iloc[0], color='#334155', alpha=.5, linestyle=':')
        ax.set(title=f'Flow · {budget} Punkte · Primärszenario', xlabel='Anteil der einbehaltenen Fälle',
               ylabel='MAE für einbehaltene Fälle (Mod.-Pp.)', xlim=(.07,1.03))
        ax.xaxis.set_major_formatter(PercentFormatter(1))
        ax.legend(frameon=False, fontsize=8, loc='lower right')
    fig.suptitle('Kalibrierstress und selektive Diagnose', weight='bold')
    save(fig, out, 'kalibrierstress_und_risiko')


def subgroups(metrics, out):
    groups = ['all', 'severe_flow', 'observed_W_unsupported', 'outside_true_target_box']
    labels = ['Alle Flüge', 'Starker Flow', 'Schwacher W-Support', 'Ist-Flow außerhalb\nder Trainingsbox']
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout='constrained')
    for ax, budget in zip(axes, (8,64)):
        p = metrics.query('scenario=="primary" and target=="flow" and budget==@budget')
        for j, (group, label) in enumerate(zip(groups, labels)):
            rows = p.loc[p.stratum.eq(group)].set_index('interval')
            if rows.empty:
                ax.text(j, .1, 'keine Flüge', ha='center', color='#475569', fontsize=9)
                continue
            for method in ('A_global','C_learned'):
                k = METHODS.index(method)
                width = rows.loc[method,'mean_width_pp']
                ax.scatter(j+(k-1.5)*.11, rows.loc[method,'coverage'], s=35+65*width,
                           c=COLORS[k], alpha=.82, edgecolor='white', linewidth=.8, zorder=3,
                           label=LABELS[k] if j==0 else None)
            ax.text(j, .12, f"{int(rows.flights.iloc[0])} Flüge", ha='center', fontsize=9)
        ax.axhline(.9, color='#334155', alpha=.5, linestyle=':')
        ax.set(title=f'Flow · {budget} Punkte', ylabel='Empirische Abdeckung',
               xticks=range(len(groups)), ylim=(0,1.05), xlim=(-.45,3.55))
        ax.set_xticklabels(labels, fontsize=8)
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.legend(frameon=False, loc='center left', fontsize=8)
    fig.suptitle('Flow-Abdeckung in Gruppen mit erhöhtem Fehlerrisiko', weight='bold')
    fig.supxlabel('Größere Kreise entsprechen breiteren mittleren Intervallen.', size=9)
    save(fig, out, 'flow_degradation_und_support')


def main(args):
    metrics = pd.read_csv(args.results / 'interval_metrics.csv')
    p = metrics.query('stratum=="all"')
    pooled = p.query('grouping=="pooled"')
    matched = pd.read_csv(args.results / 'retrospective_matched_widths.csv')
    risk = pd.read_csv(args.results / 'risk_coverage.csv')
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                        'axes.grid': True, 'grid.alpha': .20, 'pdf.fonttype': 42})
    args.out.mkdir(exist_ok=True, parents=True)
    intervals(pooled.query('scenario=="primary"'), matched, args.out)
    engines(p.query('grouping=="engine" and scenario=="primary"'), args.out)
    stress(pooled, risk, args.out)
    subgroups(metrics.query('grouping=="pooled"'), args.out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=HERE / 'results')
    parser.add_argument('--out', type=Path, default=HERE / 'figures')
    main(parser.parse_args())
