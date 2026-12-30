"""Freeze independently calculated sufficient statistics from optional refits."""
from analysis import *
import re
rows=[]
for part in range(1,6):
    for label in ['LG','LG+C20','nni','occupied','pairs']:
        if part==2 and label not in ['LG','LG+C20']:
            continue
        folder=Path('external')/f'{part}_{label}'
        tree=Phylo.read(folder/'fit.treefile','newick')
        seq=(folder/'seq').read_text().splitlines()
        ref=float(re.search('Log-likelihood of the tree: ([-.0-9]+)',(folder/'fit.iqtree').read_text())[1])
        names={v.name for v in tree.get_terminals()}
        assert names==set(l[1:] for l in seq[::2])
        path=Path('03_PHYLOGENETICS')/(folder.name+'.nwk')
        path.write_bytes((folder/'fit.treefile').read_bytes())
        edge,a,b,p=measure(tree)
        rows.append([part,label,len(names),len(seq[1]),ref,edge,a,b,p,edge/(2*p),str(path)])
save(pd.DataFrame(rows,columns='part arm tips sites lnL edge mean1 mean2 pooled R tree'.split()),data/'refits.tsv')
