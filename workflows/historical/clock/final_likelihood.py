from expanded_sim import *
from io import StringIO
import re
from scipy.special import logsumexp
def ll(t,alpha):
 rates=4*np.diff(gammainc(alpha+1,gammaincinv(alpha,np.linspace(0,1,5))))
 def walk(c):
  if c.is_terminal():
   x=(np.array(list(ef.seq[c.name]))[:,None]==letters).astype(float);x[x.sum(1)==0]=1
   return x
  y=1
  for child in c:
   mat=(V[None,:,:]*np.exp(rates[:,None,None]*lam*child.branch_length))@V.T*np.sqrt(p[None,:]/p[:,None])
   y=y*(walk(child)@mat.transpose(0,2,1))
  return y
 return np.log((walk(t.root)@p).mean(0)).sum()
lines=Path('runs/EF_pruned/out.BV').read_text().splitlines()
tree=ef.Phylo.read(StringIO(lines[3]),'newick');edges=list(tree.find_clades())[1:]
ref=np.fromstring(lines[5],sep=' ');assert np.allclose(ref,[c.branch_length for c in edges],atol=1e-6)
ml=ll(tree,1.00935);print('MLE',ml,ef.score(tree),flush=True)
assert abs(ml+35705.176055)<.1
rows=[]
for f in sorted(Path('runs/final').glob('*_*')):
 mu,var,lt,ap=map(float,f.read_text().splitlines()[0].split())
 ar=np.loadtxt(f,skiprows=1,max_rows=491);b=np.loadtxt(f,skiprows=492)
 for c,x in zip(edges,b):c.branch_length=x
 exact=ll(tree,1.00935)-ml
 rows.append([f.name,ar[246,0],ar[247,0],mu,var,np.linalg.norm(b-ref),max(b),ap,exact,exact-ap,ml])
pd.DataFrame(rows,columns='state T LUCA mu variance L2 max_b approximate_delta exact_delta error exact_MLE'.split()).to_csv('results/exact_approximate_likelihood_comparison.tsv',sep='\t',index=False)
exec(Path('scripts/profile_cv.py').read_text().split('def fit')[0])
grid=np.r_[np.arange(.05,10,.005),12,20,50,100,1000];rows=[]
for tag in ['LG','C20']:
 d=Path('runs/EF_iq')/('LG'+('+'+tag if tag!='LG' else '')+'+F+G4_full')
 txt=(d/'fit.iqtree').read_text();t=ef.Phylo.read(d/'fit.treefile','newick')
 edge=ef.score(t)[0];c,=[c for c in t.find_clades() if c.branch_length==edge];t.root_with_outgroup(c,outgroup_branch_length=edge/2)
 alpha=float(re.search('Gamma shape alpha: (.*)',txt)[1])
 rate=4*np.diff(gammainc(alpha+1,gammaincinv(alpha,np.linspace(0,1,5))))
 wt=np.array(re.findall(r'(?m)^\s+\d+\s+LG\+\S+\s+1.0000\s+([0-9.]+)',txt),float)
 if not len(wt):wt=np.ones(1)
 wt/=wt.sum();X=data;rw=np.full(4,.25)
 from expanded_sim import p as f0
 P=[f0]+[profiles['C20pi'+str(j)] for j in range(1,len(wt))]
 logsite=np.full((len(grid),232),-np.inf)
 for p,q in zip(P,wt):
  if q<=0:continue
  p=p/p.sum();Q=(exchange+exchange.T)*p;Q-=np.diag(Q.sum(1));Q/=-p@Q.diagonal()
  lam,V=np.linalg.eigh(np.sqrt(p[:,None]/p[None,:])*Q)
  def rec(c):
   if c.is_terminal():return X[c.name],0.
   val=1.;scale=0.
   for child in c:
    y,h=rec(child)
    mat=(V[None,:,:]*np.exp(rate[:,None,None]*lam*child.branch_length))@V.T*np.sqrt(p[None,:]/p[:,None])
    val=val*(y@mat.transpose(0,2,1));scale=scale+h
   v=val.max(2);return val/v[:,:,None],scale+np.log(v)
  (a,x),(b,y)=map(rec,t.root)
  for r in range(4):
   v=((a[r]*np.sqrt(p))@V)*((b[r]*np.sqrt(p))@V)
   u=np.exp(grid[:,None]*lam*rate[r])@v.T
   logsite=np.logaddexp(logsite,np.log(np.maximum(1e-300,u))+x[r]+y[r]+np.log(q*rw[r]))
 z=logsite.sum(1);a=grid[z>=z.max()-1.92073]
 print(tag,grid[z.argmax()],z.max(),min(a),max(a),z[-1]-z.max())
 rows.extend(zip([tag]*len(z),grid,z,z-z.max()))
pd.DataFrame(rows,columns='model b lnL delta'.split()).to_csv('results/EF_edge_slice.tsv',sep='\t',index=False)
