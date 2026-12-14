import pandas as pd,numpy as np
from scipy.stats import norm
from scipy.optimize import minimize
from scipy.special import logsumexp
d=pd.read_table('results/EF_expanded_rates.tsv')
assert not d.to_csv().count('Bodo') and 'P13549' in d.to_csv() and 'O64937' in d.to_csv()
d['source']=np.where(d.event.isin(['Boreoeutheria','Amniota','Tetrapoda']),'Benton 66/47/41','Moody supplementary windows')
d['usable']=d.distance>5.01e-8
d['semantics']='working minimum and soft maximum sensitivity, no target ages used'
d['gene_check']='screened cytosolic candidates, reconciliation unverified'
d.loc[d.clade=='fungus','gene_check']='broad fungal split uncertain'
d.to_csv('results/final_calibration_ledger.tsv',sep='\t',index=False)
d=d[d.usable].copy();d.to_csv('results/final_empirical_rates.tsv',sep='\t',index=False)
# Marginal composite likelihood, common event ages integrated under log windows.
# Correlated copy errors from one shared Gaussian lineage effect integrated analytically.
out=[]
for held in d.clade.unique():
 train=d[d.clade!=held];test=d[d.clade==held]
 for mode in ['common','copy','lineage','relaxed_copy','time']:
  def unpack(z):
   a,s,c,t,b=z
   return a,np.exp(s),c if mode in ['copy','lineage','relaxed_copy','time'] else 0,np.exp(t) if mode=='lineage' else 0,b if mode=='time' else 1
  groups=[]
  for cl,g in train.groupby('clade'):
   for event,u in g.groupby('event'):
    lo,hi=np.log(u.iloc[0][['min','max']].astype(float).values);p=(np.arange(100)+.5)/100
    x=np.r_[lo+(hi-lo)*p,hi-(hi-lo)*np.log(p)]
    groups.append((np.log(u.distance.values),u['copy'].values-1.5,x,np.log(np.repeat([.975,.025],100)/100),1/g.event.nunique()))
  def loss(z):
   a,s,c,t,b=unpack(z);l=0
   for y,h,x,w,weight in groups:
    sd=s*np.exp(h*z[3]) if mode=='relaxed_copy' else s+0*h
    v=np.diag(sd**2)+t**2
    e=y[:,None]-a-h[:,None]*c-b*x
    l+=weight*logsumexp(w-.5*(np.log(np.linalg.det(v))+np.sum(e*(np.linalg.inv(v)@e),axis=0)))
   return -l
  res=minimize(loss,[-2,-.3,0,-.5,1],bounds=[(-12,3),(-4,2),(-6,6),(-4,2),(.1,3)])
  assert res.success
  a,s,c,t,b=unpack(res.x)
  for r in test.itertuples():
   h=r.copy-1.5;mu=(np.log(r.distance)-a-h*c)/b
   sd=np.hypot(s*np.exp(h*res.x[3]) if mode=='relaxed_copy' else s,t)/b
   z=(np.log([r.min,r.max])-mu)/sd
   mass=norm.cdf(z[1])-norm.cdf(z[0]) if z[0]<0 else norm.sf(z[0])-norm.sf(z[1])
   out.append([held,r.event,r.copy,mode,a,s,c,t,b,np.exp(mu),sd,r.min<=np.exp(mu)<=r.max,np.log(max(mass,1e-300)),norm.sf(z[0]),res.x[3] if mode=='relaxed_copy' else 0])
o=pd.DataFrame(out,columns='held event copy model intercept sd_log copy_effect sd_event slope median_age log_age_sd inside log_window_mass p_meet_min copy_logsd_effect'.split())
o.to_csv('results/final_rate_model_validation.tsv',sep='\t',index=False)
print(o.groupby('model').agg({'inside':'sum','log_window_mass':'mean','log_age_sd':'median','p_meet_min':'mean'}).to_string())
print(o[o.model=='time'].groupby('held').slope.first())
pd.DataFrame({'event':['EF duplication','LUCA'],'date_Ga':[None,None],'status':['unestablished independent scale']*2}).to_csv('results/independent_absolute_chronology.tsv',sep='\t',index=False)
