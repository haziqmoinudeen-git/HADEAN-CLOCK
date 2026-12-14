"""Diagnostic EF simulation with design ages and known rates. Run OPENBLAS_NUM_THREADS=1."""
import ef_iq as ef
import numpy as np, pandas as pd, subprocess, tempfile, sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from scipy.special import gammainc,gammaincinv
from collections import Counter
r=Path('results')
design=pd.DataFrame([('Archean',3.2,4.2,.3,.3),('Hadean',4.1,4.4,.3,.3),('early',3.5,4.45,.3,.3),('ancient',4,7,.3,.3),('saturated',3.5,4.45,1.2,1.2),('heterogeneous',3.5,4.45,.3,.6)],columns=['scenario','luca','dup','post_rate','pre_rate'])
design['reps']=10
letters=np.array(list('ARNDCQEGHILKMFPSTWYV'))
counts=Counter(''.join(ef.seq.values()))
p=np.array([counts[c] for c in letters],float);p/=p.sum()
s=np.zeros((20,20));s[np.tril_indices(20,-1)]=np.fromstring('\n'.join(Path('software/paml/dat/lg.dat').read_text().splitlines()[:19]),sep=' ')
Q=(s+s.T)*p
Q-=np.diag(Q.sum(axis=1));Q/=-np.dot(Q.diagonal(),p)
lam,V=np.linalg.eigh(np.sqrt(p[:,None]/p[None,:])*Q)
alpha=1.0084
rates=4*np.diff(gammainc(alpha+1,gammaincinv(alpha,np.linspace(0,1,5))))
t=ef.prep(ef.seq)
other,=[x for x in t.root if all(k.name.endswith('_2') for k in x.get_terminals())]
def height(c):
    if c.is_terminal():return 0
    return 1+max(height(x) for x in c if x!=other)
def simulate(d,seed):
    g=np.random.default_rng(seed)
    idx=g.integers(4,size=232)
    out=[]
    def descend(c,x,age):
        if c.is_terminal():
            out.append('>'+c.name+'\n'+''.join(np.where(np.array(list(ef.seq[c.name]))=='-','-',letters[x]))+'\n')
        for child in c:
            if child==other:
                new=d.luca;bl=2*d.pre_rate*(d.dup-d.luca)
            else:
                new=age*height(child)/height(c);bl=(age-new)*d.post_rate
            M=(V[None,:,:]*np.exp(rates[:,None,None]*lam*bl))@V.T*np.sqrt(p[None,:]/p[:,None])
            y=(g.random((232,1))>M[idx,x,:].cumsum(axis=1)).sum(axis=1)
            descend(child,y,new)
    descend(t.root,g.choice(20,232,p=p),d.luca)
    return ''.join(out)
def run(n):
    d=design.iloc[n%6]
    seed=54321+n
    with tempfile.TemporaryDirectory(dir=None) as tmp:
        w=Path(tmp)
        (w/'aln').write_text(simulate(d,seed))
        ef.Phylo.write(t,w/'topo','newick',plain=True)
        code=subprocess.call(['/usr/bin/time','-f','%e\t%U\t%S\t%M\t%x','-o','stats',sys.argv[1],'-s','aln','-te','topo','-m','LG+F+G4','-seed',str(seed),'-keep-ident','-pre','fit'],cwd=w,stdout=subprocess.DEVNULL)
        assert code==0
        b,m,rho,*_=ef.score(ef.Phylo.read(w/'fit.treefile','newick'))
        return [seed,d.scenario,2*d.pre_rate*(d.dup-d.luca),d.post_rate*d.luca,b,m,rho,*(w/'stats').read_text().split(),sum(f.stat().st_size for f in w.iterdir())]
import random,subprocess,tempfile,sys,statistics,re
def fit(seed):
    indices=random.Random(seed).choices(range(232),k=232)
    with tempfile.TemporaryDirectory(dir=None) as tmp:
        d=Path(tmp)
        (d/'aln').write_text(''.join('>'+k+'\n'+''.join(v[i] for i in indices)+'\n' for k,v in ef.seq.items()))
        ef.Phylo.write(ef.prep(ef.seq),d/'topo','newick',plain=True)
        code=subprocess.call(['/usr/bin/time','-f','%e\t%U\t%S\t%M\t%x','-o','stats',sys.argv[1],'-s','aln','-te','topo','-m','LG+F+G4','-seed',str(seed),'-keep-ident','-pre','fit'],cwd=d,stdout=subprocess.DEVNULL)
        stats=(d/'stats').read_text().strip()
        size=sum(f.stat().st_size for f in d.iterdir())
        assert not code
        return seed,*ef.score(ef.Phylo.read(d/'fit.treefile','newick')),stats,size
from concurrent.futures import ProcessPoolExecutor
def execute(x):
 kind,n=x
 return kind,run(n) if kind=='sim' else fit(n)
if __name__=='__main__':
 import shutil
 assert shutil.disk_usage('.').free>10800000000
 kinds={'sim':'EF_simulation_branch_recovery','boot':'EF_bootstrap'}
 paths={k:r/(v+'_expanded.tsv') for k,v in kinds.items()}
 for k,path in paths.items():
  if not path.exists():shutil.copy(r/(kinds[k]+'.tsv'),path)
 seen={k:set(pd.read_table(path).seed) for k,path in paths.items()}
 jobs=[]
 for i in range(10,200):
  if i>=20 and i+123411 not in seen['boot']:jobs.append(('boot',123411+i))
  for j in [2,4,5,0,1,3]:
   n=i*6+j
   if 54321+n not in seen['sim']:jobs.append(('sim',n))
 with ProcessPoolExecutor(int(sys.argv[2])) as pool:
  for kind,row in pool.map(execute,jobs):
   with open(paths[kind],'a') as f:print(*row,sep='\t',file=f)
