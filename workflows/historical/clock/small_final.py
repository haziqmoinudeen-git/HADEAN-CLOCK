from pathlib import Path
import tempfile,subprocess,pandas as pd,numpy as np
from scipy.special import roots_legendre
from scipy.stats import ks_2samp
exe=Path('software/paml/src/mcmctree').resolve()
rows=[]
for post in [0,1]:
 with tempfile.TemporaryDirectory(dir=None) as d:
  w=Path(d)
  (w/'tree').write_text("4 1\n((a,b)#1,(c,d)#1)'U(3,1e-300)';\n")
  (w/'aln').write_text('4 8\n'+''.join(f'{p}  ACGTACGT\n' for p in 'abcd'))
  (w/'bv').write_text('4\n(a:0.5,b:0.5,(c:0.5,d:0.5):0.5);\n'+'0.5 '*5+'\n'+'0 '*5+'\nHessian\n')
  with (w/'bv').open('a') as h:np.savetxt(h,-4*np.eye(5))
  (w/'run').write_text(f'''seed = 113399
seqfile = aln
treefile = tree
outfile = out
mcmcfile = trace
usedata = {2*post} bv 0
duplication = 1
clock = 1
rgene_gamma = 2 2
print = 1
burnin = 10000
sampfreq = 5
nsample = 50000
''')
  z=subprocess.run([exe,'run'],cwd=w,stdout=subprocess.PIPE,stderr=subprocess.STDOUT);assert not z.returncode,z.stdout[-600:]
  a=pd.read_table(w/'trace',sep=r'\s+').tail(50000)
  print(a.head(1))
  # Independent Metropolis port in age, log rate coordinates
  def logp(t,l,u):
   r=np.exp(u);return 2*u-2*r-post*2*(4*(l*r-.5)**2+(2*(t-l)*r-.5)**2)
  rng=np.random.default_rng(31107);x=np.tile([2.,1.,0.],(128,1));samples=[]
  for i in range(2500):
   for j in range(3):
    y=x.copy();y[:,j]+=rng.uniform(-1,1,len(x))
    ok=(y[:,0]<3)&(y[:,1]>0)&(y[:,1]<y[:,0])&(np.log(rng.random(len(x)))<logp(*y.T)-logp(*x.T))
    x[ok]=y[ok]
   if i>=500:samples.append(x.copy())
  sims=np.vstack(samples)
  g,v=roots_legendre(100);u=np.log((g+1)*7);p=np.linspace(0,3,1501)
  for j in range(2):
   t=p[:,None];y=(g+1)/2
   T,L=(t,t*y) if not j else (t+(3-t)*y,t)
   dens=sum(wt*np.exp(logp(T,L,z)-z) for z,wt in zip(u,v))@v*(p if not j else 3-p)
   cdf=np.cumsum(dens)-.5*dens;cdf=(cdf-cdf[0])/(cdf[-1]-cdf[0])
   a0=a.iloc[:,1+j].values;a1=sims[:,j]
   rows.append([post,j,dens@p/dens.sum(),a0.mean(),a1.mean(),np.interp(.5,cdf,p),np.median(a0),np.median(a1),ks_2samp(a0,a1).statistic,a0.reshape(100,-1).mean(1).std()/10,sims[:,j].reshape(-1,128).mean(0).std()/np.sqrt(128)])
pd.DataFrame(rows,columns='post node_index mean_quad mean_PAML mean_port median_quad median_PAML median_port KS MCSE_PAML MCSE_port'.split()).to_csv('results/sampler_quadrature_comparison.tsv',sep='\t',index=False)
