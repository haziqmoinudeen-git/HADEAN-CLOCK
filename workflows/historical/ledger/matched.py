"""Conditional remeasurement of dated contrasts, entirely from snapshot."""
import sys,os,re
from pathlib import Path
from scipy.special import gammainc,gammaincinv
import numpy as np,pandas as pd
home=Path.cwd()
os.chdir('clock')
sys.path.insert(0,str(Path('scripts').resolve()))
# Reuse accession projection, frog repair, event definitions only.
source=Path('scripts/ef_holdout.py').read_text()
exec(source.split('# LG equilibrium')[0])
profiles={l.split()[1]:np.fromstring(l.split('=')[1].strip('; '),sep=' ') for l in Path('data/profile_frequencies.txt').read_text().splitlines()}
letters='ARNDCQEGHILKMFPSTWYV'
A=np.array([list(x) for x in ef.seq.values()])
assert A.shape==(197,232)
out=[];summary=[]
for label in ['native','LG','WAG','C10','C20','C40','C60','C_core','C_core_C20']:
 core=label.startswith('C_core')
 mask=pd.read_table('results/EF_structure_map.tsv').C_core.values if core else np.ones(232,bool)
 n=mask.sum()
 matrix='WAG' if label=='WAG' else 'LG'
 arr=np.array(Path('software/paml/dat/'+matrix.lower()+'.dat').read_text().split()[:210],float)
 X=np.zeros((20,20));X[np.tril_indices(20,-1)]=arr[:190];X+=X.T
 if label=='native':p=arr[190:];alpha=1.;weights=[1.]
 else:
  d=Path('runs/EF_structure')/label if core else Path('runs/research2')/label if label in ['C10','C40','C60'] else Path('runs/EF_iq')/(matrix+('+C20' if label=='C20' else '')+'+F+G4_full')
  txt=(d/'fit.iqtree').read_text()
  alpha=float(re.search('Gamma shape alpha: (.*)',txt)[1])
  weights=np.array(re.findall(r'(?m)^\s+\d+\s+LG\+\S+\s+1.0000\s+([0-9.]+)',txt),float)
  if not len(weights):weights=np.ones(1)
  weights/=weights.sum()
  p=np.array([(A[:,mask]==x).sum() for x in letters],float)
  assert np.allclose(p/p.sum(),np.array(re.findall(r'pi\(.\) = ([0-9.]+)',txt),float),atol=.0002)
 p=p/p.sum()
 assert len(weights)==(1+int(label.split('C')[-1]) if label[-1].isdigit() else 1)
 g=np.geomspace(1e-7,12,1400)
 r=4*np.diff(gammainc(alpha+1,gammaincinv(alpha,np.linspace(0,1,5))))
 J=np.zeros((len(g),20,20))
 for j,wt in enumerate(weights):
  pi=p if not j else profiles['C'+str(len(weights)-1)+'pi'+str(j)]
  Q=X*pi;Q-=np.diag(Q.sum(1));Q/=-pi@Q.diagonal()
  l,u=np.linalg.eigh(np.sqrt(pi[:,None]/pi[None,:])*Q)
  m=u*np.sqrt(pi[:,None])
  J+=wt*((m*np.exp(g[:,None,None]*l*r[:,None]).mean(1)[:,None,:])@m.T)
 assert J.min()>0 and np.allclose(J.sum((1,2)),1)
 logj=np.log(J.reshape(len(g),400))
 rng=np.random.default_rng(613014)
 W=np.vstack((np.ones(n),rng.multinomial(n,np.ones(n)/n,500)))
 def fit(i,j):
  c=np.zeros((n,400))
  for k,(a,b) in enumerate(zip(np.array(list(seq[i]))[mask],np.array(list(seq[j]))[mask])):
   if a in letters and b in letters:c[k,20*letters.index(a)+letters.index(b)]=1
  v=c.sum(0)>0
  ix=((W@c[:,v])@logj[:,v].T).argmax(1)
  assert ix.max()<1399
  return g[ix]/2
 rows=[]
 for name,cl,lo,hi,left,right in events:
  age=np.r_[np.sqrt(lo*hi),np.exp(rng.uniform(np.log(lo),np.log(hi),500))]
  for j in range(2):
   d=np.mean([fit(x,y) for x,y in itertools.product(left[j].split(),right[j].split())],0)
   z=d/age
   rows.append([label,n,alpha,name,j+1,d[0],z[0],*np.quantile(z[1:],[.025,.975]),sum(d[1:]<=5.01e-8),d[0]>5.01e-8])
 if label=='native':
  assert np.allclose(np.array([x[5:6]+x[7:10] for x in rows]),pd.read_table('results/EF_expanded_rates.tsv')[['distance','q025','q975','floor_draws']],rtol=1e-10,atol=1e-12)
 out+=rows
 v=[x[6] for x in rows if x[-1]]
 summary.append([label,len(v),np.median(v),np.quantile(v,.95),max(v),max(x[8] for x in rows if x[-1])])
 print(summary[-1])
pd.DataFrame(out,columns='model sites alpha event copy halfpath rate q025 q975 floors usable'.split()).to_csv(home/'matched_events.tsv',sep='\t',index=False)
pd.DataFrame(summary,columns='model n median p95 max max_q975'.split()).to_csv(home/'matched_summary.tsv',sep='\t',index=False)
