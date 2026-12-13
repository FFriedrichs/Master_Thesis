"""Generate vector PDF and 300 dpi PNG figures for the controlled learning pilot."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from diagnostic_training import HERE

METHODS = ('J2_cal','R_cal','NN_sensor','NN_diagnostic')
LABELS = {'J2_cal':'J2 kalibriert','R_cal':'Forest kalibriert',
          'NN_sensor':'Netz · Sensor-Loss','NN_diagnostic':'Netz · Diagnose-Loss'}
COLORS = {'J2_cal':'#576471','R_cal':'#796092','NN_sensor':'#247687','NN_diagnostic':'#B15B38'}


def save(fig,out,name):
    fig.savefig(out/f'{name}.pdf',bbox_inches='tight')
    fig.savefig(out/f'{name}.png',dpi=300,bbox_inches='tight')
    plt.close(fig)


def performance(metrics,out):
    base = metrics.query('aggregation=="macro" and gain_sd_pct==.5 and cal_bias_pct==0')
    panels = [('eff','all','Efficiency'),('flow','all','Flow'),('flow','severe_flow','Starke Flow-Degradation')]
    fig,axes = plt.subplots(1,3,figsize=(11.1,3.8),layout='constrained')
    group = np.arange(2)
    for axis,(target,stratum,title) in zip(axes,panels):
        by = base.query('target==@target and stratum==@stratum').pivot(index='budget',columns='method',values='mae_pp')
        for k,method in enumerate(METHODS):
            axis.bar(group+(k-1.5)*.2,by.loc[[8,64],method],width=.18,color=COLORS[method],label=LABELS[method])
        axis.set(title=title,ylabel='Makro-MAE [pp]',xticks=group,xticklabels=['8 Punkte','64 Punkte'])
        axis.grid(axis='y',alpha=.2)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='outside upper center',ncol=4,frameon=False)
    save(fig,out,'diagnose_mae')


def paired(metrics,out):
    base=metrics.query('aggregation=="engine" and cal_bias_pct==0 and gain_sd_pct==.5 and target=="flow" and stratum=="all"')
    fig,axes=plt.subplots(1,2,figsize=(9,3.65),sharey=True,layout='constrained')
    for axis,budget in zip(axes,(8,64)):
        val=base.query('budget==@budget').pivot(index='engine',columns='method',values='mae_pp')
        x=np.arange(len(val))
        for k,method in enumerate(('NN_sensor','J2_cal')):
            label='Diagnose-Loss minus '+('Sensor-Loss' if k==0 else 'J2')
            axis.bar(x+(k-.5)*.36,val.NN_diagnostic-val[method],width=.32,color=COLORS[method],label=label)
        axis.axhline(0,color='#202020',lw=.8)
        axis.set(xticks=x,xticklabels=val.index.astype(int),xlabel='Gehaltene Engine',title=f'{budget} Punkte')
        axis.grid(axis='y',alpha=.2)
    axes[0].set_ylabel('Änderung des Flow-MAE [pp]')
    fig.legend(*axes[0].get_legend_handles_labels(),loc='outside upper center',ncol=2,frameon=False)
    save(fig,out,'flussfehler_je_engine')


def stress(metrics,out):
    base=metrics.query('aggregation=="macro" and target=="flow" and stratum=="all" and gain_sd_pct==.5')
    fig,axes=plt.subplots(1,2,figsize=(9.5,3.65),sharey=True,layout='constrained')
    for axis,budget in zip(axes,(8,64)):
        val=base.query('budget==@budget').pivot(index='cal_bias_pct',columns='method',values='mae_pp')
        for method in METHODS:
            axis.plot(val.index,val[method],marker='o',label=LABELS[method],color=COLORS[method])
        axis.set(xticks=[-.05,0,.05],xticklabels=['−0,05','0','+0,05'],xlabel='Bias der Nc-Kalibrierbeobachtung [pp]',
                 title=f'{budget} Punkte')
        axis.grid(axis='y',alpha=.2)
    axes[0].set_ylabel('Flow-MAE [pp]')
    fig.legend(*axes[0].get_legend_handles_labels(),loc='outside upper center',ncol=4,frameon=False)
    save(fig,out,'kalibrierbias_flow')


def main(results,out):
    out.mkdir(exist_ok=True,parents=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    metrics=pd.read_csv(results/'health_metrics.csv')
    performance(metrics,out)
    paired(metrics,out)
    stress(metrics,out)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--results',type=Path,default=HERE/'results')
    cli.add_argument('--out',type=Path,default=HERE/'figures')
    args=cli.parse_args()
    main(args.results,args.out)
