"""Evaluate IQ-TREE folds by pruning using training frequencies, parameters and trees."""
from expanded_sim import letters,ef,s as exchange
import re,numpy as np,pandas as pd
from scipy.special import gammainc,gammaincinv,logsumexp
from pathlib import Path
w=Path('runs/research2')
profiles={l.split()[1]:np.fromstring(l.split('=')[1].strip('; '),sep=' ') for l in Path('data/profile_frequencies.txt').read_text().splitlines()}
A=np.array([list(x) for x in ef.seq.values()])
data={n:(np.array(list(seq))[:,None]==letters[None,:]).astype(float) for n,seq in ef.seq.items()}
for v in data.values():v[v.sum(1)==0]=1
def fit(tag,train):
 d=w/tag if 'fold' in tag else Path('runs/EF_iq')/('LG'+('+'+tag if tag!='LG' else '')+'+F+G4_full')
 txt=(d/'fit.iqtree').read_text();tree=ef.Phylo.read(d/'fit.treefile','newick')
 alpha=float(re.search('Gamma shape alpha: (.*)',txt)[1])
 rates=4*np.diff(gammainc(alpha+1,gammaincinv(alpha,np.linspace(0,1,5))))
 weights=np.array(re.findall(r'(?m)^\s+\d+\s+LG\+\S+\s+1.0000\s+([0-9.]+)',txt),float)
 if not len(weights):weights=np.ones(1)
 weights/=weights.sum()
 f=np.array([(A[:,train]==x).sum() for x in letters],float);f/=f.sum()
 P=[f]+[profiles['C20pi'+str(j)] for j in range(1,len(weights))]
 assert len(P)==(21 if tag.startswith('C') else 1)
 assert max(abs(f-np.array(re.findall(r'pi\(.\) = ([0-9.]+)',txt),float)))<.0002
 ll=[];sat=[]
 for p,wt in zip(P,weights):
  if wt<=0:continue
  Q=(exchange+exchange.T)*p;Q-=np.diag(Q.sum(1));Q/=-p@Q.diagonal()
  val,V=np.linalg.eigh(np.sqrt(p[:,None]/p[None,:])*Q)
  def mat(b):return (V[None,:,:]*np.exp(rates[:,None,None]*val*b))@V.T*np.sqrt(p[None,:]/p[:,None])
  def rec(c):
   if c.is_terminal():return data[c.name]
   y=1
   for child in c:y=y*(rec(child)@mat(child.branch_length).transpose(0,2,1))
   return y
  ll.append(np.log((rec(tree.root)@p).mean(0))+np.log(wt))
  sat.append([wt*(np.diagonal(mat(dist),axis1=1,axis2=2)@p).mean() for dist in [1.6924477032,2.6818155066,1000]])
 l=logsumexp(ll,axis=0)
 ref=float(re.search('Log-likelihood of the tree: ([-.0-9]+)',txt)[1])
 print(tag,ref,l[train].sum(),l[train].sum()-ref,flush=True)
 return l,ref,np.sum(sat,axis=0)
rows=[];sites=[]
for fold in [-1,0,1,2]:
 test=np.random.default_rng(67231).permutation(232)[fold::3] if fold>=0 else np.array([],int)
 train=np.setdiff1d(np.arange(232),test)
 pred=[]
 for mod in ['LG','C20']:
  tag=mod+('fold'+str(fold) if fold>=0 else '')
  l,ref,sat=fit(tag,train);pred.append(l)
  rows.append([tag,fold,len(test),ref,l[train].sum(),l[test].sum(),*sat])
 for j in (test if fold>=0 else train):sites.append([fold,j+1,pred[0][j],pred[1][j],pred[1][j]-pred[0][j]])
pd.DataFrame(rows,columns='fit fold test_n IQ_train recomputed_train test_lnL identity169 identity268 identity_limit'.split()).to_csv('results/EF_profile_CV.tsv',sep='\t',index=False)
pd.DataFrame(sites,columns='fold site LG C20 gain'.split()).to_csv('results/EF_profile_sites.tsv',sep='\t',index=False)
