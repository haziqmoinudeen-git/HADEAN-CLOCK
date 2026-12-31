"""Optional branch refits after retrieve.py."""
from analysis import *
import subprocess
from concurrent.futures import ThreadPoolExecutor
from io import StringIO
import os
def fit(item):
    i,model=item
    aln=next(Path('external').rglob('*p%d.phy'%i))
    header,*lines=aln.read_text().splitlines()
    sequences={l.split()[0]:l.split()[1] for l in lines if l.strip() and l.split()[1].strip('-')}
    base=Path('external')/f'{i}_{model}'
    base.mkdir(exist_ok=True)
    (base/'seq').write_text(''.join('>'+n+'\n'+s+'\n' for n,s in sequences.items()))
    tree=Phylo.read(StringIO(next(Path('external').rglob(f'in_p{i}.BV')).read_text().split(';')[0].strip()[3:].strip().replace(': ',':')+';'),'newick')
    for tip in list(tree.get_terminals()):
        if tip.name not in sequences:
            tree.prune(tip)
    Phylo.write(tree,base/'tree','newick',plain=True)
    if "--prepare" in __import__("sys").argv: return
    flags=['-te','tree']
    if i==2:
        Path(base/'tree').write_bytes(Path('03_PHYLOGENETICS/fixed').read_bytes())
    with open(base/'out','w') as log:
        subprocess.run([os.getenv('IQTREE','iqtree'),'-s','seq','-m',model+'+F+G4','-seed','127731','-keep-ident','-pre','fit','-redo',*flags],cwd=base,stdout=log,stderr=subprocess.STDOUT,check=True)
    print(i,model,measure(Phylo.read(base/'fit.treefile','newick')),flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(fit,itertools.product([1,3,4,5,2],['LG','LG+C20'])))
