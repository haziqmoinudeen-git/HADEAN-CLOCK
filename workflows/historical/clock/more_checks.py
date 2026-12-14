from expanded_sim import *
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
import os
maps=pd.read_table(r/'EF_structure_map.tsv')
mask=maps.C_core.to_numpy();a=np.array([list(x) for x in ef.seq.values()])
tree=ef.Phylo.read('runs/research2/free/fit.treefile','newick')
txt=Path('runs/EF_iq/LG+C20+F+G4_full/fit.iqtree').read_text()
weights=np.array(re.findall(r'(?m)^\s+\d+\s+LG\+\S+\s+1.0000\s+([0-9.]+)',txt),float)
weights/=weights.sum()
P=np.array([p]+[np.fromstring(l.split('=')[1].strip('; '),sep=' ') for l in Path('data/profile_frequencies.txt').read_text().splitlines() if l.startswith('frequency C20pi')])
P/=P.sum(1)[:,None];assert P.shape==(21,20)
Q=(s+s.T)*P[:,None,:];k=np.arange(20);Q[:,k,k]=-Q.sum(2);Q/=(-np.sum(P*Q[:,k,k],1))[:,None,None]
lam2,V2=np.linalg.eigh(np.sqrt(P[:,:,None]/P[:,None,:])*Q)
rr=4*np.diff(gammainc(2.0718,gammaincinv(1.0718,np.linspace(0,1,5))))
from functools import lru_cache
@lru_cache(None)
def transition(bl):
 return (((V2[:,None,:,:]*np.exp(rr[:,None,None]*lam2[:,None,None,:]*bl))@V2.transpose(0,2,1)[:,None,:,:])*np.sqrt(P[:,None,None,:]/P[:,None,:,None])).cumsum(3)
def composition(g):
 profile=g.choice(21,232,p=weights);rate=g.integers(4,size=232);out={}
 def visit(c,x,age):
  if c.is_terminal():out[c.name]=letters[x]
  for child in c:
   if child==other:new=3.5;bl=.57
   else:new=age*height(child)/height(c);bl=(age-new)*.3
   y=(g.random((232,1))>transition(bl)[profile,rate,x,:]).sum(1)
   visit(child,y,new)
 visit(t.root,(g.random((232,1))>P[profile].cumsum(1)).sum(1),3.5)
 return np.where(a=='-','-',np.array([out[k] for k in ef.seq]))
def calc(pair):
 label,i=pair;seed=814000+1000*labels.index(label)+i;g=np.random.default_rng(seed)
 if label=='C20_to_LG':x=composition(g)
 elif label=='core_blocks':
  ids=[]
  for dom in [1,2]:
   cols=np.flatnonzero(mask&(maps.domain.to_numpy()==dom))
   ids.extend(cols[((g.integers(len(cols),size=(len(cols)//5+1,1))+np.arange(5))%len(cols)).ravel()[:len(cols)]])
  x=a[:,ids]
 elif label=='core_sites':x=a[:,g.choice(np.flatnonzero(mask),mask.sum())]
 elif label=='free_tree':x=a[:,g.integers(232,size=232)]
 with tempfile.TemporaryDirectory(dir=None) as tmp:
  w=Path(tmp);(w/'aln').write_text(''.join('>'+n+'\n'+''.join(v)+'\n' for n,v in zip(ef.seq,x)))
  ef.Phylo.write(tree if label=='free_tree' else t,w/'topo','newick',plain=True)
  with (w/'log').open('w') as f:
   cmd=['/usr/bin/time','-o','stats','-f','%e %U %S %M %x','iqtree','-s','aln','-te','topo','-m','LG+F+G4','-seed',str(seed),'-keep-ident','-pre','fit']
   u=subprocess.Popen(cmd,cwd=w,stdout=f,stderr=f);print(datetime.now(),label,seed,u.pid,flush=True);assert not u.wait()
  pre,post,rho,*_=ef.score(ef.Phylo.read(w/'fit.treefile','newick'))
  return [label,seed,pre,post,rho,*(w/'stats').read_text().split(),sum(f.stat().st_size for f in w.iterdir())]
labels=['C20_to_LG','core_sites','core_blocks','free_tree']
if __name__=='__main__':
 path=r/'EF_additional.tsv'
 if not path.exists():path.write_text('scenario seed pre post rho wall_s user_s system_s peak_KiB exit work_bytes\n'.replace(' ','\t'))
 seen=set(pd.read_table(path).seed)
 with ProcessPoolExecutor(1) as pool:
  jobs=[(l,i) for i in range(int(sys.argv[1])) for j,l in enumerate(labels) if 814000+1000*j+i not in seen]
  for v in pool.map(calc,jobs):
   with path.open('a') as f:print(*v,sep='\t',file=f)
