from ef_clock import configs,d
from pathlib import Path
from scipy.stats import rankdata,norm,gamma
import pandas as pd,numpy as np
import sys
d=Path(sys.argv[1]) if len(sys.argv)>1 else d
def diag(x):
 m,n=x.shape;x=x.reshape(2*m,n//2);m,n=x.shape
 def z(y):return norm.ppf((rankdata(y).reshape(y.shape)-.375)/(y.size+.25))
 def stats(y):
  W=y.var(1,ddof=1).mean();V=(1-1/n)*W+y.mean(1).var(ddof=1)
  if W==0 or V==0:return np.inf,0
  a=y-y.mean(1,keepdims=True)
  c=np.fft.irfft(abs(np.fft.rfft(a,n=2*n))**2,n=2*n)[:,:n].mean(0)/n
  r=1-(W-c)/V;r[0]=1
  pair=np.minimum.accumulate(r[:2*(n//2)].reshape(-1,2).sum(1))
  return np.sqrt(V/W),m*n/max(1,2*sum(pair[pair>0])-1)
 h,e=stats(z(x))
 return max(h,stats(z(abs(x-np.median(x))))[0]),e,min(stats((x<=q).astype(float))[1] for q in np.quantile(x,[.05,.95]))
a=[];r=[];c=[]
for lab,(ty,h,b,luca) in configs.items():
 for post in [0,1]:
  parts=[]
  for p in sorted(d.glob(f'{lab}_{post}_*.tsv.gz')):
   x=pd.read_table(p);assert x.maxHardError.max()<1e-9
   name=p.name.split('.')[0]
   lines=(d/(name+'.log')).read_text().splitlines()
   z=lines[0].split()
   w,u,s,m,code=lines[-1].split()
   r.append(dict(name=name,seed=z[0],burn=z[2],thin=z[3],n=len(x),root_type=ty,shape=h,rate_or_upper=b,root_prior_nominal_mean=h/b if ty==4 else b*.5,luca_direct=luca,wall=w,user=u,sys=s,rss=m,exit=code,compressed_bytes=p.stat().st_size,acc_dup=lines[2].split()[1],acc_luca=lines[2].split()[2],acc_rates=lines[2].split()[3]))
   parts.append(x)
   for t in (['dup','luca','mu','sigma2','lnL'] if post else ['dup','luca']):
    y=x[t].to_numpy();c.append(dict(name=name,param=t,mean=y.mean(),q025=np.quantile(y,.025),median=np.median(y),q975=np.quantile(y,.975),first=y[:len(y)//2].mean(),second=y[len(y)//2:].mean()))
  if len(parts)<4:continue
  for t in (['dup','luca','mu','sigma2','lnL'] if post else ['dup','luca']):
   y=np.array([x[t] for x in parts]);h1,e,f=diag(y)
   a.append(dict(lab=lab,post=post,param=t,n=y.size,mean=y.mean(),sd=y.std(),q025=np.quantile(y,.025),median=np.median(y),q975=np.quantile(y,.975),rhat=h1,bulk=e,tail=f,near1pct=np.mean(y>.99*b) if ty==2 and t in ('dup','luca') else np.nan,corr_mu=np.corrcoef(y.ravel(),np.concatenate([x.mu for x in parts]))[0,1] if post else np.nan,mcse_mean=y.std()/np.sqrt(e) if e else np.nan,diagnostic='pass' if h1<1.01 and min(e,f)>=400 else 'fail'))
for k,v in [('diagnostics',a),('resources',r),('traces',c)]:
 pd.DataFrame(v).to_csv('results/'+d.name+'_'+k+'.tsv',sep='\t',index=False)
print(pd.DataFrame(a)[['lab','post','param','q025','median','q975','rhat','bulk','tail']].round(3).to_string(index=False))
