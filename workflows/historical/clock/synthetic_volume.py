from pathlib import Path
import subprocess,tempfile,numpy as np,pandas as pd
from scipy.stats import kstest
exe=Path('software/paml/src/mcmctree').resolve()
rows=[]
for m in (1,2,4,8,16,32,64,77):
 for mode in ('plain','bounded','two') if m in (4,16) else ('plain',):
  with tempfile.TemporaryDirectory(dir=None) as d:
   w=Path(d);s=2*m+2;seed=10501+2*m
   def tree(p):
    t=p+'0'
    for j in range(1,m+1):
     lab='#'+str(j)
     if p=='a' and (mode!='plain' and j==1 or mode=='two' and j==2):lab='['+lab+' B{'+('0.1,0.5' if j==1 else '0.6,1.0')+',1e-300,1e-300}]'
     t=f'({t},{p}{j})'+lab
    return t
   (w/'tree').write_text(f"{s} 1\n({tree('a')},{tree('b')})'U(7,1e-300)';\n")
   (w/'aln').write_text(f'{s} 8\n'+''.join(f'{p}{i}  ACGTACGT\n' for p in 'ab' for i in range(m+1)))
   (w/'run').write_text(f'''seed = {seed}
seqfile = aln
treefile = tree
outfile = out
mcmcfile = trace
usedata = 0
duplication = 1
clock = 1
rgene_gamma = 2 2
print = 1
burnin = 5000
sampfreq = 3
nsample = 20000
''')
   z=subprocess.run([exe,'run'],cwd=w,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
   if z.returncode:raise RuntimeError(z.stdout[-600:])
   a=pd.read_csv(w/'trace',sep=r'\s+');a=a.iloc[-20000:];x=a.iloc[:,1].values
   y=a.iloc[:,2].values
   k={'plain':0,'bounded':1,'two':2}[mode]
   l,h=[(0,0),(.1,.5),(.6,1)][k];n=m-k+1
   def cdf(t):
    if not k:return (t/7)**n
    return (np.maximum(0,t-l)**(n+1)-np.maximum(0,t-h)**(n+1))/((7-l)**(n+1)-(7-h)**(n+1))
   grid=np.linspace(0,7,50001);q=np.interp([.025,.5,.975],cdf(grid),grid)
   row=[m,mode,seed,*q,*np.quantile(x,[.025,.5,.975]),kstest(x,cdf).statistic,x.reshape(50,-1).mean(1).std(ddof=1)/np.sqrt(50),sum(x>7),sum(y>=x),max(abs(y-a.iloc[:,m+2].values)),sum((a.iloc[:,m+1]<l)|(a.iloc[:,m+1]>h)) if k==1 else sum((a.iloc[:,m]<l)|(a.iloc[:,m]>h)) if k else 0]
   print(row,flush=True);rows.append(row)
   pd.DataFrame(rows,columns='m mode seed theory025 theory50 theory975 sample025 sample50 sample975 KS meanMCSE root_viol order_or_rounding mirror_diff upper_cal_viol'.split()).to_csv('results/synthetic_tree_prior_validation.tsv',sep='\t',index=False)
