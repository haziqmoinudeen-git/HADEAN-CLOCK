"""Optional, after retrieve.py. EF and missing bootstrap reproduction."""
from refit import *
def run(name,seq,model,seed,tree='03_PHYLOGENETICS/fixed'):
    target=Path('external')/name
    target.mkdir(exist_ok=True)
    (target/'seq').write_text(seq)
    args=[os.environ.get('IQTREE','iqtree'),'-s','seq','-m',model+'+F+G4','-seed',str(seed),'-keep-ident','-pre','fit','-redo']
    if tree:
        args+=['-te',str(Path(tree).resolve())]
    else:
        args+=['-alrt','1000','-ninit','10','-ntop','3','-nbest','2','-n','12']
    with open(target/'out','w') as stream:
        subprocess.run(args,cwd=target,stdout=stream,check=True)
    edge,a,b,p=measure(Phylo.read(target/'fit.treefile','newick'))
    return edge/(2*p)
if __name__=='__main__':
    import random,sys
    lines=Path('external/EF.fa').read_text().splitlines()
    def subset(columns):
        return ''.join(n+'\n'+''.join(s[j] for j in columns)+'\n' for n,s in zip(lines[::2],lines[1::2]))
    if 'boot' in sys.argv:
        for seed in read('EF_bootstrap_expanded').seed:
            print(seed,run(str(seed),subset(random.Random(seed).choices(range(232),k=232)),'LG',seed))
    else:
        for model in ['LG','LG+C20','LG+C40','LG+C60']:
            print(model,run('ef'+model,subset(range(232)),model,127731))
        for mask in ['C_core','D_confident','B_GTPase']:
            print(mask,run(mask,subset(np.flatnonzero(read('EF_structure_map')[mask])),'LG',127731))
        print('free',run('free',subset(range(232)),'LG',223401,None))
        print('freeC20',run('freeC20',subset(range(232)),'LG+C20',127731,'external/free/fit.treefile'))
