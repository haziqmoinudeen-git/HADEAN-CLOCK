"""Common early null, family-specific masks, empirical frequencies and fitted gamma shape."""
import expanded_sim as e
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import subprocess,tempfile,sys,numpy as np,pandas as pd,re
from Bio import Phylo,SeqIO
from scipy.special import gammainc,gammaincinv
from datetime import datetime
def calc(args):
 i,j=args;seed=940000+1000*i+j
 d=Path('runs/other',str(i)+'_LG+F+G4')
 a={v.id:str(v.seq) for v in SeqIO.parse(d/'seq','fasta')};t=Phylo.read(d/'topo','newick')
 other,=[v for v in t.root if all(x.name.endswith('_2') for x in v.get_terminals())]
 assert len(t.root)==3
 f=''.join(a.values());p=np.array([f.count(l) for l in e.letters],float);p/=p.sum()
 q=(e.s+e.s.T)*p;q-=np.diag(q.sum(1));q/=-p@q.diagonal()
 lam,V=np.linalg.eigh(np.sqrt(p[:,None]/p[None,:])*q)
 alpha=float(re.search('Gamma shape alpha: (.*)',(d/'fit.iqtree').read_text())[1])
 rates=4*np.diff(gammainc(alpha+1,gammaincinv(alpha,np.linspace(0,1,5))))
 g=np.random.default_rng(seed);n=len(next(iter(a.values())));idx=g.integers(4,size=n);out=[]
 def height(x):return 0 if x.is_terminal() else 1+max(height(c) for c in x if c!=other)
 def visit(c,x,age):
  if c.is_terminal():out.append('>'+c.name+'\n'+''.join(np.where(np.array(list(a[c.name]))=='-','-',e.letters[x]))+'\n')
  for child in c:
   if child==other:new=3.5;b=.57
   else:new=age*height(child)/height(c);b=(age-new)*.3
   m=(V[None,:,:]*np.exp(rates[:,None,None]*lam*b))@V.T*np.sqrt(p[None,:]/p[:,None])
   visit(child,(g.random((n,1))>m[idx,x,:].cumsum(1)).sum(1),new)
 visit(t.root,g.choice(20,n,p=p),3.5)
 with tempfile.TemporaryDirectory(dir=None) as tmp:
  w=Path(tmp);(w/'seq').write_text(''.join(out))
  proc=subprocess.Popen(['/usr/bin/time','-f','%e %U %S %M %x','-o','stats','iqtree','-s','seq','-te',(d/'topo').resolve(),'-m','LG+F+G4','-seed',str(seed),'-keep-ident','-pre','fit'],cwd=w,stdout=subprocess.DEVNULL)
  print(datetime.now(),seed,proc.pid,flush=True);assert proc.wait()==0
  b,m,r,*_=e.ef.score(Phylo.read(w/'fit.treefile','newick'))
  return [i,j,seed,n,len(a),alpha,b,m,r,*(w/'stats').read_text().split(),sum(x.stat().st_size for x in w.iterdir())]
if __name__=='__main__':
 p=Path('results/selection_pilot.tsv')
 if not p.exists():p.write_text('family replicate seed sites tips alpha pre post rho wall_s user_s system_s peak_KiB exit work_bytes\n'.replace(' ','\t'))
 done=set(pd.read_table(p).seed)
 with ProcessPoolExecutor(1) as pool:
  for x in pool.map(calc,[(i,j) for j in range(int(sys.argv[1])) for i in [1,3,4,5] if 940000+1000*i+j not in done]):
   with p.open('a') as f:print(*x,sep='\t',file=f)
 v=pd.read_table(p).pivot(index='replicate',columns='family',values='rho')
 a=pd.read_table('results/EF_magnitude_draws.tsv');v[2]=a[a.scenario=='early'].sort_values('seed').rho.values[:len(v)]
 v['max']=v.max(axis=1);v.to_csv('results/selection_max.tsv',sep='\t')
 print(v.describe())
