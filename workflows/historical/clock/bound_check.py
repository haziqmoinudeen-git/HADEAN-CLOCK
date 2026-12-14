from pathlib import Path
import pandas as pd,numpy as np
cal=pd.read_table('results/calibration_dependency_ledger.tsv')
rows=[]
for d in sorted(Path('runs/checked').glob('*')):
 if not (d/'usage').exists():continue
 a=pd.read_table(d/'mcmc.txt.gz')
 label=d.name.split('_')[0];bad=np.zeros(len(a),bool);nodes=[]
 for r in cal.itertuples():
  if r.node in (248,368) and label in ('B','E','F','C1','C2'):continue
  lo=r.lower_Ga if r.left_tail<1e-90 else 0
  hi=r.upper_Ga if r.right_tail<1e-90 else np.inf
  if r.node==247 and label in ('A','B','C1','C2','E','F'):hi=float(d.name.split('_')[1])
  v=a['t_n'+str(r.node)].values;f=(v<lo-1e-6)|(v>hi+1e-6)
  if f.any():nodes.append(str(r.node))
  bad|=f
 rows.append(dict(run=d.name,rows=len(a),outside=bad.sum(),nodes=','.join(nodes),last_bad=np.where(bad)[0][-1]+1 if bad.any() else 0))
pd.DataFrame(rows).to_csv('results/pilot_bound_checks.tsv',sep='\t',index=False)
