from refit import *
def train(job):
    i,mod,k=job
    src=Path('external')/f'{i}_LG'
    rows=(src/'seq').read_text().splitlines()
    width=len(rows[1])
    held=set(np.random.default_rng(67231).permutation(width)[k::3])
    dest=Path('external')/f'cv_{i}_{mod}_{k}'
    dest.mkdir(exist_ok=True)
    (dest/'train').write_text(''.join(l+'\n' if l.startswith('>') else ''.join(v for j,v in enumerate(l) if j not in held)+'\n' for l in rows))
    with open(dest/'out','w') as log:
        subprocess.run([os.getenv('IQTREE','iqtree'),'-s','train','-te','../'+src.name+'/tree','-m',mod+'+F+G4','-seed','127731','-keep-ident','-pre','fit','-redo'],cwd=dest,stdout=log,check=True)
if __name__=='__main__':
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(train,itertools.product([5,4,3,1],['LG','LG+C20'],range(3))))
