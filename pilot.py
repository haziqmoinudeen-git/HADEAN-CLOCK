from refit import *
import random,time
src=Path('external/2_LG/seq').read_text().splitlines()
def one(seed):
    d=Path(f'external/pilot{seed}')
    d.mkdir(exist_ok=True)
    if (d/'fit.treefile').exists():
        return
    idx=random.Random(seed).choices(range(232),k=232)
    (d/'seq').write_text(''.join(s+'\n' if s.startswith('>') else ''.join(s[j] for j in idx)+'\n' for s in src))
    args=[os.getenv('IQTREE','iqtree'),'-s','seq','-m','LG+C60+F+G4','-seed',str(seed),'-keep-ident','-pre','fit','-te','../../03_PHYLOGENETICS/fixed']
    st=time.time()
    with (d/'out').open('w') as fil:
        subprocess.run(args,cwd=d,stdout=fil,stderr=subprocess.STDOUT,check=True)
    e,a,b,p=measure(Phylo.read(d/'fit.treefile','newick'))
    print(seed,e,p,e/(2*p),time.time()-st,flush=True)

if __name__=='__main__':
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(one,range(123411,123431)))
