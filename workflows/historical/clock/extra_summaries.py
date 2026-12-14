from scipy.stats import binomtest
import pandas as pd,numpy as np
x=pd.read_table('results/EF_additional.tsv')
assert x.seed.nunique()==800 and not x.exit.any()
out=[]
for label,y in x.groupby('scenario'):
 assert len(y)==200
 a=y.rho
 z={'scenario':label,'n':len(a),'median':a.median(),'p025':a.quantile(.025),'p975':a.quantile(.975),'p95':a.quantile(.95),'p99':a.quantile(.99),'max':a.max(),'sd':a.std(),'cov':y.pre.cov(y.post)}
 for v in [.4897,.7114,.936,6,7,8]:
  k=sum((a if v<1 else (a+1)*4.2)>v)
  ci=binomtest(k,len(a)).proportion_ci()
  z.update({f'n_gt{v}':k,f'lo_{v}':ci.low,f'hi_{v}':ci.high})
 out.append(z)
pd.DataFrame(out).to_csv('results/EF_additional_summary.tsv',sep='\t',index=False)
