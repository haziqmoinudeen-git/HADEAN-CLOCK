"""Incremental fits. All paths relative to the publication branch."""
from refit import *
import time,sys
from pathlib import Path
root=Path('external')
def execute(job):
    part,k,fold=job
    m='LG+C'+str(k)
    src=root/f'{part}_LG'
    dest=root/(f'{part}_{m}' if fold<0 else f'cv_{part}_{m}_{fold}')
    dest.mkdir(exist_ok=True)
    if (dest/'done').exists() or ((dest/'fit.treefile').exists() and (dest/'fit.iqtree').exists()):
        return
    start=time.time()
    seq=(src/'seq').read_text().splitlines()
    width=len(seq[1])
    held=set(np.random.default_rng(67231).permutation(width)[fold::3]) if fold>=0 else set()
    (dest/'train').write_text(''.join(s+'\n' if s.startswith('>') else ''.join(c for i,c in enumerate(s) if i not in held)+'\n' for s in seq))
    cmd=[os.getenv('IQTREE','iqtree'),'-s','train','-te','../'+src.name+'/tree','-m',m+'+F+G4','-seed','127731','-keep-ident','-pre','fit']
    with (dest/'out').open('w') as log:
        subprocess.run(cmd,cwd=dest,stdout=log,stderr=subprocess.STDOUT,check=True)
    edge,u,v,p=measure(Phylo.read(dest/'fit.treefile','newick'))
    (dest/'done').write_text(str(time.time()-start))
    print(part,k,fold,edge/(2*p),time.time()-start,flush=True)
if __name__=='__main__':
    jobs=[(2,10,f) for f in range(3)]
    jobs.extend((i,k,f) for f,k,i in itertools.product([-1,0,1,2],[60,40,10],[4,5,3,1]))
    with ThreadPoolExecutor(int(os.environ.get('WORKERS','5'))) as pool:
        list(pool.map(execute,jobs))
