from refit import *
def refit(job):
    i,label=job
    src=Path('external')/f'{i}_LG'
    dest=src.parent/f'{i}_{label}'
    dest.mkdir(exist_ok=True)
    if (dest/'fit.treefile').exists():
        return
    rows=(src/'seq').read_text().splitlines()
    sequences=dict(zip([l[1:] for l in rows[::2]],rows[1::2]))
    t=Phylo.read(src/'tree','newick')
    params=['-te','tree']
    if label=='pairs':
        for n in list(sequences):
            if n[:-1]+str(3-int(n[-1])) not in sequences:
                del sequences[n]
                t.prune(n)
    if label=='occupied':
        arrays=[np.array([list(v) for n,v in sequences.items() if n.endswith(c)]) for c in '12']
        mask=np.min([(x!='-').mean(axis=0) for x in arrays],axis=0)>=.8
        sequences={n:''.join(np.array(list(v))[mask]) for n,v in sequences.items()}
    if label=='nni':
        params=['-t','tree','-n','2','-ninit','5','-ntop','2','-nbest','1']
    Phylo.write(t,dest/'tree','newick',plain=True)
    (dest/'seq').write_text(''.join('>'+n+'\n'+v+'\n' for n,v in sequences.items()))
    with open(dest/'out','w') as out:
        subprocess.run([os.getenv('IQTREE','iqtree'),'-s','seq','-m','LG+F+G4','-seed','128731','-keep-ident','-pre','fit','-redo',*params],cwd=dest,stdout=out,stderr=subprocess.STDOUT,check=True)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(refit,itertools.product([1,3,4,5],['pairs','occupied','nni'])))
