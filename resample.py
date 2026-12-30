"""Site bootstrap for the four comparative pairs, with fixed splits."""
from refit import *
import random
def replicate(item):
    part,seed=item
    src=Path('external')/f'{part}_LG'
    dest=Path('external')/f'boot_{part}_{seed}'
    dest.mkdir(exist_ok=True)
    tree=dest/'fit.treefile'
    if not tree.exists():
        rows=(src/'seq').read_text().splitlines()
        width=len(rows[1])
        sites=random.Random(seed).choices(range(width),k=width)
        (dest/'seq').write_text(''.join(line+'\n' if line.startswith('>') else ''.join(line[j] for j in sites)+'\n' for line in rows))
        subprocess.run([os.getenv('IQTREE','iqtree'),'-s','seq','-te','../'+src.name+'/tree','-m','LG+F+G4','-seed',str(seed),'-keep-ident','-pre','fit','-redo'],cwd=dest,stdout=subprocess.DEVNULL,check=True)
    e,a,b,p=measure(Phylo.read(tree,'newick'))
    return part,seed,e,a,b,p,e/(2*p)
if __name__=='__main__':
    with ThreadPoolExecutor(5) as pool:
        rows=list(pool.map(replicate,((i,s) for s in range(142001,142101) for i in [3,4,5,1])))
    save(pd.DataFrame(rows,columns='part seed edge copy1 copy2 pooled R'.split()),data/'refit_boot.tsv')
