from atp_measure import *
from expanded_sim import letters,s as exchange
import re
from Bio import SeqIO
from scipy.special import logsumexp
t=Phylo.read(StringIO(trees[0]),'newick')
c,=[x for x in t.get_nonterminals() if sum(labels(x).values())==759 and set(labels(x))==cat]
edge=c.branch_length;t.root_with_outgroup(c,outgroup_branch_length=edge/2)
seq={x.id:str(x.seq) for x in SeqIO.parse(next(D.glob('*h055.faa')),'fasta')}
assert len(seq)==1520 and set(seq)==set(x.name for x in t.get_terminals())
X={n:(np.array(list(v))[:,None]==letters[None,:]).astype(float) for n,v in seq.items()}
for v in X.values():v[v.sum(1)==0]=1
print(set(''.join(seq.values()))-set(letters),flush=True)
f=np.array([float(v) for v in re.findall(r'pi\(.\) = ([0-9.]+)',txt)]);f/=f.sum()
profiles=[f]+[np.fromstring(l.split('=')[1].strip('; '),sep=' ') for l in Path('data/C50.txt').read_text().splitlines()]
wt=np.array(re.findall(r'(?m)^\s+\d+\s+LG\+\S+\s+1.0000\s+([0-9.]+)',txt),float);wt/=wt.sum()
assert len(wt)==len(profiles)==51
rate=np.array([.2469,.7003,1.5386,3.1096]);rw=np.array([.3221,.3716,.186,.1203])
grid=np.unique(np.r_[np.arange(.002,1.501,.002),edge,1.75,2.,2.5,3.,4.,6.,10.])
logsite=np.full((len(grid),350),-np.inf)
for j,(p,q) in enumerate(zip(profiles,wt)):
 if q==0:continue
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
 print(j,logsite[grid==edge].sum(),flush=True)
rng=np.random.default_rng(15431)
v=grid[(rng.multinomial(350,np.ones(350)/350,1000)@logsite.T).argmax(1)]
ll=logsite.sum(1)
pd.DataFrame({'edge':grid,'lnL':ll}).to_csv('results/ATP_edge_profile.tsv',sep='\t',index=False)
pd.DataFrame({'edge':v,'rho_fixed_post':v/(2*rows[0]['post'])}).to_csv('results/ATP_edge_conditional_boot.tsv',sep='\t',index=False)
print('fit',grid[ll.argmax()],ll.max(),np.quantile(v,[.025,.5,.975]))
