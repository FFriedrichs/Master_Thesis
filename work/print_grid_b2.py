"""Kompakte Tabellen und Prüfungen für die Übergabe."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
root=Path('/workspace/work/b2_grid')
st=pd.read_csv(root/'stability.csv')
e=pd.read_csv(root/'metrics_by_engine.csv')
f=pd.read_csv(root/'flow_error_partitions.csv')
assignment=pd.read_csv(root/'fold_target_ranges.csv')
i=pd.read_csv(root/'factorial_effects_macro.csv')
p=pd.read_csv(root/'predictions_oof.csv',float_precision='round_trip')
c=json.loads((root/'experiment_config.json').read_text())
prior=pd.read_csv(root.parent/'b2_physics'/'predictions_oof.csv',float_precision='round_trip')
assert p.shape==(24960,37) and p.h5_row.is_unique
assert len(st)==96 and len(e)==192 and len(f)==256 and len(i)==40
assert len(list((root/'checkpoints').glob('*.npz')))==72
assert len(pd.read_csv(root/'feature_permutation.csv'))==480
for t in ('HPC_eff_mod','HPC_flow_mod'):
 for m,l in ((0,'A Rohsensoren'),(1,'C T30/T24'),(2,'C T30−T24'),
             (4,'C Nc korrigiert'),(8,'C Ps30/P24'),(15,'B Alle vier')):
  np.testing.assert_allclose(prior[f'{l} | {t}'],p[f'm{m:02d}_{t}'],rtol=0,atol=1e-13)
 for m in range(16):
  er=p[f'm{m:02d}_{t}']-p[f'actual_{t}']
  g=pd.DataFrame({'err':er,'engine':p.engine}).groupby('engine').err
  q=e.loc[e.target.eq(t)&e['mask'].eq(m)].sort_values('engine')
  np.testing.assert_allclose(q.mae,g.apply(lambda z:z.abs().mean()))
  np.testing.assert_allclose(q.rmse,g.apply(lambda z:(z*z).mean()**0.5))
  np.testing.assert_allclose(q.bias,g.mean())
print('Validated all combinations, historical predictions, fold metrics and importance completeness.')
macro=st[st.group=='alle 6']
winners={}
for target in ('HPC_eff_mod','HPC_flow_mod'):
 a=macro.loc[macro.target.eq(target)]
 winners[target]=a.sort_values('mae').iloc[0]['mask']
 print(target)
 print(a[['mask','combination','mae','rmse','mae_gain_pct','rmse_gain_pct','mae_wins','rmse_wins']].round(6).to_string(index=False))
 print('Winning and B variant group metrics')
 print(st.loc[st.target.eq(target)&st['mask'].isin([15,winners[target]])][
   ['mask','group','mae_gain_pct','rmse_gain_pct','mae_wins','rmse_wins']].round(5).to_string(index=False))
 print('Winning and B variant by engine')
 print(e.loc[e.target.eq(target)&e['mask'].isin([15,winners[target]])][
   ['mask','engine','mae','rmse','bias','mae_gain_pct','rmse_gain_pct']].round(6).to_string(index=False))
 print('Factorial MAE effects')
 print(i.loc[i.target.eq(target)&i.metric.eq('mae')].sort_values(['order','mean_gain']).round(7).to_string(index=False))
top=[0,15,int(winners['HPC_flow_mod'])]
print('Flow partitions')
print(f.loc[f['mask'].isin(top)&f.subset.isin(['alle','innerhalb','außerhalb','stark','stark innerhalb','stark außerhalb'])][
  ['mask','engine','subset','n','flights','mae','rmse','bias','squared_error_sum']].round(6).to_string(index=False))
print('Training target support')
print(assignment.loc[assignment.target.eq('HPC_flow_mod')&assignment.engine.isin([5,6])].round(6).to_string(index=False))
print('Performance matrix as percentage MAE / RMSE per engine')
for target,q in e.groupby('target',sort=False):
 print(target)
 for mask,r in q.groupby('mask',sort=True):
  r=r.sort_values('engine')
  cells=[f"{mae:+.1f} / {rmse:+.1f}".replace('.',',') for mae,rmse in zip(r.mae_gain_pct,r.rmse_gain_pct)]
  print(f'| {mask:02d} | {" | ".join(cells)} |')
