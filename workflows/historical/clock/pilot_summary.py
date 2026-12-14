import gzip,re,hashlib
import pandas as pd,numpy as np
from pathlib import Path
from scipy.stats import rankdata,norm
from scipy.spatial.distance import jensenshannon
O=Path('results')
def save(n,a):pd.DataFrame(a).to_csv(O/(n+'.tsv'),sep='\t',index=False)
def diag(x):
 x=x.reshape(4,-1);m,n=x.shape
 def z(y):return norm.ppf((rankdata(y).reshape(y.shape)-.375)/(y.size+.25))
 def stats(y):
  W=y.var(1,ddof=1).mean();V=(1-1/n)*W+y.mean(1).var(ddof=1)
  if W==0 or V==0:return np.inf,0
  a=y-y.mean(1,keepdims=True)
  r=[1]+[1-(W-(a[:,:-k]*a[:,k:]).sum()/(n*m))/V for k in range(1,n)]
  pairs=[]
  for t in np.array(r).reshape(-1,2).sum(1):
   if t<=0:break
   pairs.append(min(pairs[-1],t) if pairs else t)
  return np.sqrt(V/W),m*n/max(1,2*sum(pairs)-1)
 h,e=stats(z(x))
 return max(h,stats(z(abs(x-np.median(x))))[0]),e,min(stats((x<=q).astype(float))[1] for q in np.quantile(x,[.05,.95]))
base=[];cross=[];conv=[];rows=[];raw={};resources=[]
for d in sorted(Path('runs/checked').glob('*')):
 if not (d/'usage').exists():continue
 name=d.name;log=gzip.open(d/'log.gz','rt').read();ctl=(d/'run.ctl').read_text()
 w,u,s,m,exitcode=(d/'usage').read_text().splitlines()[-1].split()
 resources.append(dict(run=str(d),wall_seconds=w,user_s=u,system_s=s,peak_KiB=m,exit=exitcode,seed=re.search('seed = (\\d+)',ctl)[1],bytes_saved=sum(p.stat().st_size for p in d.iterdir() if not p.is_symlink())))
 if exitcode!='0':print(name,log[-150:]);continue
 a=pd.read_table(d/'mcmc.txt.gz');pairs=re.findall(r'node (\d+) is mirrored by node (\d+)',log)
 if pairs:
  errors=[(a[f't_n{int(i)+1}']-a[f't_n{int(j)+1}']).abs().max() for i,j in pairs]
  cross.append(dict(run=name,links=len(pairs),max_difference=max(errors),samples=len(a),luca_pair=('247','367') in pairs,luca_calibration='B(3.347' in (d/'tree').read_text() or 'B{3.347' in (d/'tree').read_text()))
 if '_' not in name or name=='published_cb':
  base.append(dict(run=name,initial=float(re.search(r'lnL0 =\s*(\S+)',log)[1]),final=a.lnL.iloc[-1],samples=len(a),resets=log.count('Resetting'),status='technical only'));continue
 l,b,p,j=name.split('_');raw[l,float(b),int(p),int(j)]=a
save('baseline_reproduction',base);save('cross_bracing_validation',cross)
save('software_validation',[dict(program='mcmctree',version='4.10.7 June 2023',sha256=hashlib.sha256(Path('software/paml/src/mcmctree').read_bytes()).hexdigest(),control='tutorial.tsv',status='sampling verified')])
save('checked_resources',resources)
el=[];comp=[]
for l,b,p,j in raw:
 if j or (l,b,p,1) not in raw:continue
 for t in ['t_n247','t_n248','t_n368','mu','sigma2']+([] if p else ['lnL']):
  def series(k,t=t):return np.array([raw[l,b,k,i][t] for i in [0,1]])
  x=series(p);h,e,tail=diag(x)
  key=dict(test=l,bound=b,prior=p,parameter=t,status='invalid age trace' if l=='E' else 'nonstationary pilot')
  conv.append(dict(**key,rhat=h,bulk_ess=e,tail_ess=tail,first_half=x[:,:50].mean(),last_half=x[:,50:].mean()))
  if not t.startswith('t_'):continue
  med=np.median(x,axis=1)
  rows.append(dict(**key,mean=x.mean(),median=np.median(x),q025=np.quantile(x,.025),q975=np.quantile(x,.975),chain1=med[0],chain2=med[1],near_1pct=((x>=.99*b)&(x<=b)).mean(),above4=(x>4).mean(),above44=(x>4.4).mean(),above454=(x>4.54).mean(),corr_mu=np.corrcoef(x.ravel(),series(p,'mu').ravel())[0,1],rhat=h))
  if not p and (l,b,1,1) in raw:
   y=series(1);hist=lambda v:np.histogram(v,bins=20,range=(0,max(b,x.max(),y.max())))[0]
   comp.append(dict(**key,prior_median=np.median(y),post_median=np.median(x),JS_nats=jensenshannon(hist(x),hist(y))**2))
  if b>4.52 and l in ['A','B']:
   lo=7 if b>7 else 4.52
   v=np.array([raw[l,lo,p,i][t].median() for i in [0,1]])
   g=np.log(med/v)/np.log(b/lo)
   el.append(dict(**key,lower=lo,chain1=g[0],chain2=g[1],pooled=np.log(np.median(x)/np.median(np.concatenate([raw[l,lo,p,i][t] for i in [0,1]])))/np.log(b/lo)))
save('root_bound_sensitivity',rows);save('root_bound_elasticity',el);save('mcmc_convergence',conv);save('prior_posterior_age_comparison',comp)
for name,labels in [('rate_prior',['B','C1','C2']),('cross_bracing',['B','E'])]:save(name+'_sensitivity',[r for r in rows if r['test'] in labels and r['bound']==7])
