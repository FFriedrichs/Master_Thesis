"""Generate the three German-language figures as vector PDF and 300 dpi PNG."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from models import GROUPS, HERE

COLORS = {'A': '#265784', 'B': '#208579', 'C': '#AD512B', 'A_time': '#6586AD',
          'C_time': '#B58257', 'R': '#66707C', 'R_noNc': '#795586'}
STYLES = {'A': ('o', '-'), 'B': ('s', '-'), 'C': ('^', '-'), 'A_time': ('o', '--'),
          'C_time': ('^', '--'), 'R': ('D', ':'), 'R_noNc': ('D', '-.')}
LABELS = {'A': 'A · konstant', 'B': 'B · bedingt', 'C': 'C · physikalisch gruppiert',
          'A_time': 'A · mit Flugkorrelation', 'C_time': 'C · mit Flugkorrelation',
          'R': 'Random Forest', 'R_noNc': 'Random Forest ohne Nc'}


def save(fig, out, name):
    fig.savefig(out / f'{name}.pdf', bbox_inches='tight')
    fig.savefig(out / f'{name}.png', dpi=300, bbox_inches='tight')
    plt.close(fig)


def performance(results, out):
    metrics = pd.read_csv(results / 'health_macro.csv')
    flow = metrics.query('target == "flow" and stratum == "all"')
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.7), layout='constrained')
    for budget, first, second in zip((8, 64), axes[:, 0], axes[:, 1]):
        complete = flow.query('budget == @budget and mode == "full" and estimator in ["free","R","R_noNc"]').copy()
        complete['method'] = np.where(complete.covariance.eq('historical'), complete.estimator, complete.covariance)
        for method in LABELS:
            rows = complete.loc[complete.method.eq(method)].sort_values('level_pct')
            mark, style = STYLES[method]
            first.plot(rows.level_pct, rows.mae_pp, marker=mark, linestyle=style,
                       color=COLORS[method], ms=4, lw=1.6, label=LABELS[method])
        first.set(title=f'{budget} Punkte · freier Nc-Gain', ylabel='Flow-MAE [pp]',
                  xticks=[0., .1, .25, .5], xlabel='SD des injizierten Nc-Gains [%]', ylim=(0, .66))
        first.grid(axis='y', alpha=.2)
        clean = flow.query('budget == @budget and mode == "full" and estimator == "fixed" and level_pct == 0').set_index('covariance')
        missing = flow.query('budget == @budget and mode == "missing"').set_index('covariance')
        variants = ['A', 'B', 'C', 'A_time', 'C_time']
        for k, table in enumerate((clean, missing)):
            for j, variant in enumerate(variants):
                position = k + (j - 2) * .145
                second.bar(position, table.loc[variant, 'mae_pp'], width=.125, color=COLORS[variant])
        second.plot([.62, 1.39], [missing.loc['historical', 'mae_pp']] * 2,
                    color=COLORS['R_noNc'], linestyle='-.', linewidth=1.7)
        second.set(title=f'{budget} Punkte · kalibriert / ohne Nc', ylabel='Flow-MAE [pp]', ylim=(0, .66),
                   xticks=[0, 1], xticklabels=['Sauber, Gain null', 'Nc fehlt'])
        second.grid(axis='y', alpha=.2)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc='outside upper center', ncol=4, frameon=False)
    save(fig, out, 'flow_mae_messregime')


def projection(results, out):
    data = pd.read_csv(results / 'outer_projections.csv.gz')
    data = data.query('mode == "full" and estimator == "free" and budget == 8 and level_pct == .5')
    flight = data.groupby(['engine', 'cycle'], as_index=False).agg(
        exact=('exact_flow_pp', 'mean'), tang=('bounded_flow_pp', 'mean'),
        linear=('linear_flow_pp', 'mean'), weak=('weak_score', 'mean'), orth=('orthogonal_norm', 'mean'),
        active=('health_boundary', 'mean'))
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), layout='constrained')
    fields = [('weak', 'Schwache Projektion [normiert]', 'Fehler entlang der schwachen Richtung'),
              ('linear', 'Unbeschränkter Tangentenfehler [pp]', 'Einfluss der Health-Grenzen'),
              ('tang', 'Beschränkter Tangentenfehler [pp]', 'Beschränkte Näherung')]
    for axis, (field, label, title) in zip(axes, fields):
        for active, col, mark, note in ((False, '#316788', 'o', 'Innerhalb der Box'),
                                         (True, '#B65E38', '^', 'Mind. eine aktive Grenze')):
            use = flight.loc[flight.active.gt(0) == active]
            axis.scatter(use[field], use.exact, s=12, alpha=.56, color=col, marker=mark, linewidths=0,
                         label=note, rasterized=True)
        if field in ('linear', 'tang'):
            both = flight[[field, 'exact']].to_numpy()
            hi, lo = both.max(), both.min()
            axis.plot([lo, hi], [lo, hi], color='#333333', linewidth=.75, linestyle=':')
        axis.axhline(0., color='#C1C1C1', linewidth=.7)
        axis.set(xlabel=label, title=title)
    axes[0].set_ylabel('Beobachteter Flow-Fehler [pp]')
    fig.legend(*axes[0].get_legend_handles_labels(), loc='outside upper center', ncol=2, frameon=False)
    save(fig, out, 'diagnostische_fehlerprojektion')


def correlations(results, out):
    x = pd.read_csv(results / 'sensor_correlations.csv')
    summary = x.groupby(['sensor_i', 'sensor_j']).correlation.agg(['median', 'std'])
    names = [name for group in GROUPS.values() for name in group]
    matrices = [np.eye(len(names)), np.zeros((len(names), len(names)))]
    for (a, b), row in summary.iterrows():
        i, j = names.index(a), names.index(b)
        for table, field in zip(matrices, ('median', 'std')):
            table[i, j] = table[j, i] = row[field]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5), layout='constrained')
    styles = [('Median über 30 innere Splits', 'RdBu_r', -1., 1.),
              ('Streuung zwischen den Splits', 'magma_r', 0., .15)]
    for axis, matrix, (title, cmap, low, high) in zip(axes, matrices, styles):
        image = axis.imshow(matrix, vmin=low, vmax=high, cmap=cmap, interpolation='none')
        axis.set(xticks=range(len(names)), yticks=range(len(names)), yticklabels=names, title=title)
        axis.set_xticklabels(names, rotation=45, ha='right')
        for boundary in np.cumsum([len(x) for x in GROUPS.values()])[:-1] - .5:
            axis.axhline(boundary, color='#353535', linewidth=.8)
            axis.axvline(boundary, color='#353535', linewidth=.8)
        fig.colorbar(image, ax=axis, shrink=.74, label='Korrelation' if low < 0 else 'Standardabweichung')
    save(fig, out, 'innere_fehlerkorrelationen')


def main(results, out):
    out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False,
                         'pdf.fonttype': 42, 'figure.dpi': 140, 'savefig.facecolor': 'white'})
    performance(results, out)
    projection(results, out)
    correlations(results, out)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--results', type=Path, default=HERE / 'results')
    cli.add_argument('--out', type=Path, default=HERE / 'figures')
    args = cli.parse_args()
    main(args.results, args.out)
