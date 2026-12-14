from pathlib import Path
import numpy as np,pandas as pd,networkx as nx,re,io
from Bio import Phylo
from scipy.stats import gamma
from scipy.integrate import cumulative_trapezoid
D=Path('results')
def save(k,rows,cols):pd.DataFrame(rows,columns=cols.split()).to_csv(D/(k+'.tsv'),sep='\t',index=False)
raw=Path('runs/checked/published_cb/tree').read_text().splitlines()[1]
labels=re.findall(r"\[.*?\]|#\d+|'[^']+'",raw)
it=iter(range(len(labels)))
t=Phylo.read(io.StringIO(re.sub(r"\[.*?\]|#\d+|'[^']+'",lambda m:'N'+str(next(it)),raw)),'newick')
ids={};classes={};cal={};R=246
probe=np.loadtxt('runs/EF_clock/probe',skiprows=1,max_rows=491)
for i,c in enumerate(t.get_nonterminals(),R):
 s=labels[int(c.name[1:])] if c.name else ''
 j=classes.setdefault(re.search(r'#\d+',s)[0],i) if '#' in s else i
 ids[c]=j
 assert (probe[i,2] if probe[i,2]>0 else i)==j
 if 'B{' in s:
  cal[j]=list(map(float,s.split('{')[1].split('}')[0].split(',')))
  assert np.allclose(cal[j],probe[j,5:9],atol=0)
assert len(cal)==13 and len(ids)==245
G=nx.transitive_reduction(nx.DiGraph((ids[c],ids[d]) for c in ids for d in c if d in ids))
order=list(nx.topological_sort(G));L=order[1]
def bounded(C):return set().union(*[nx.descendants(G,j)|{j} for j in C])
C=set(cal)-{L};B=bounded(C);m=len(G)-1-len(B)
print(len(G),G.size(),len(B),m,flush=True)
save('temporal_dimension_inventory',[[i,j,','.join(map(str,G.predecessors(j))),str(cal.get(j,'U(4.52)' if j==R else '')),j in B,j!=R and j not in B,j==L] for i,j in enumerate(ids.values(),R)],'paml0 class0 parents0 published_cal bounded_after_removal scaling_after_removal shared_LUCA')
stats=pd.read_csv(D/'clock_recovered.tsv',sep='\t')
rows=[]
for lab,a,b in [('U7',0,7),('U13',0,13.8),('G2b50',2,.5),('G2b25',2,.25),('G4b50',4,.5)]:
 q=np.array([.025,.5,.975]);p=gamma.ppf(q,m+a,scale=1/b) if a else b*q**(1/(m+1))
 obs=stats.query("lab==@lab and post==0 and param=='dup'").iloc[0]
 rows.append([lab,m,*p,obs.q025,obs['median'],obs.q975,obs['median']-p[1]])
save('analytical_vs_sampled_priors',rows,'lab m q025 q50 q975 obs025 obs50 obs975 residual50')
save('analytical_prior_predictions',[[j,(j+1)/(j+2),2**(-1/(j+1)),(j+1)/((j+2)**2*(j+3)),1-.99**(j+1),1-.95**(j+1),1] for j in [1,2,4,8,16,32,64,m,123]],'m mean_over_B median_over_B variance_over_B2 last1pct last5pct elasticity')
# Sequential importance, partition power of a shared child equally over incoming arcs
def prepare(C):
 d={};lut={}
 for j in order[:0:-1]:
  d[j]=1+sum(d[k]/G.in_degree(k) for k in G[j] if k not in C)
  if j in C:
   a,b,l,r=cal[j];z=(1-l-r)/(b-a)
   x=np.linspace(a if l<1e-90 else .0001,b if r<1e-90 else b+60*r/z,20001)
   f=np.exp(np.minimum(0,np.log(x/a))*(z*a/l-1)-np.maximum(0,x-b)*(z/r))*x**(d[j]-1)
   F=cumulative_trapezoid(f,x,initial=0);lut[j]=(x,F/F[-1])
 return d,lut
def integrate(T,seed,d,lut,n=8192,tail=False):
 rng=np.random.default_rng(seed);x={R:np.full(n,float(T))};w=np.ones(n);scale=0
 for j in order[1:]:
  pars=list(G.predecessors(j));A=np.minimum.reduce([x[k] for k in pars]);u=rng.random(n)
  if j in lut:
   v,F=lut[j];p=np.interp(A,v,F);w*=p;x[j]=np.interp(u*p,F,v)
  else:
   x[j]=A*u**(1/d[j])
   if len(pars)>1:
    for k in pars:w*=(A/x[k])**(d[j]/len(pars))
  if tail and j==L:w*=(4.52-x[j])*(x[j]>=3.347)
  if w.sum()**2<.35*n*(w@w):
   scale+=np.log(w.mean());idx=np.searchsorted(np.cumsum(w)/w.sum(),(np.arange(n)+rng.random())/n)
   x={k:v[idx] for k,v in x.items() if any(c not in x for c in G[k])};w[:]=1
 return scale+np.log(w.mean())
if __name__=='__main__':
 rows=[]
 for direct in [False,True]:
  dims=0 if direct else m;args=prepare(set(cal) if direct else C)
  for T in ([3.6,4,4.52,5,7,13.8,40,160] if not direct else [4,4.4,4.52,5,7]):
   v=np.array([[integrate(T*np.exp(h),7203+i,*args) for h in [-.01,0,.01]] for i in range(10)])
   y=np.exp(v);der=np.log(y[:,2].mean()/y[:,0].mean())/.02
   se=(y[:,2]/y[:,2].mean()-y[:,0]/y[:,0].mean()).std(ddof=1)/.02/np.sqrt(len(y))
   rows.append([direct,T,dims,np.log(y[:,1].mean())+dims*np.log(T),dims+der,se,y[:,1].std(ddof=1)/y[:,1].mean()/np.sqrt(len(y))]);print(rows[-1],flush=True)
   save('root_age_volume_scaling',rows,'direct T m logV_plus_constant m_eff MCSE relative_SE_V')
