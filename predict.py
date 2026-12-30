"""Independent pruning with the training tree and mixture parameters."""
from analysis import *
from scipy.special import gammainc,gammaincinv,logsumexp
import re,os
root=Path('external')
letters=np.array(list('ARNDCQEGHILKMFPSTWYV'))
exchange=np.zeros((20,20))
exchange[np.tril_indices(20,-1)]=np.fromstring('\n'.join((root/'lg.dat').read_text().splitlines()[:19]),sep=' ')
profiles={l.split()[1]:np.fromstring(l.split('=')[1].strip('; '),sep=' ') for l in (root/'profiles').read_text().splitlines()}
def score(i,model,k):
    d=root/f'cv_{i}_{model}_{k}'
    lines=(root/f'{i}_LG'/'seq').read_text().splitlines()
    seq=dict(zip([n[1:] for n in lines[::2]],lines[1::2]))
    width=len(lines[1])
    held=np.random.default_rng(67231).permutation(width)[k::3]
    train=np.setdiff1d(np.arange(width),held)
    counts=np.array([list(s) for s in seq.values()])
    freq=np.array([(counts[:,train]==aa).sum() for aa in letters],float)
    freq/=freq.sum()
    report=(d/'fit.iqtree').read_text()
    tree=Phylo.read(d/'fit.treefile','newick')
    shape=float(re.search('Gamma shape alpha: (.*)',report)[1])
    rates=4*np.diff(gammainc(shape+1,gammaincinv(shape,np.linspace(0,1,5))))
    mix=np.array(re.findall(r'(?m)^\s+\d+\s+LG\+\S+\s+1.0000\s+([0-9.]+)',report),float)
    if not len(mix):
        mix=np.ones(1)
    mix/=mix.sum()
    assert len(mix)==(21 if model=='LG+C20' else 1)
    obs={}
    for n,s in seq.items():
        mask=(np.array(list(s))[:,None]==letters).astype(float)
        mask[mask.sum(1)==0]=1
        obs[n]=mask
    parts=[]
    for j,w in enumerate(mix):
        if w==0:
            continue
        p=profiles[f'C20pi{j}'] if j else freq
        q=(exchange+exchange.T)*p
        q-=np.diag(q.sum(1))
        q/=-p@q.diagonal()
        balance=np.sqrt(p[:,None]/p[None,:])
        eigen,vectors=np.linalg.eigh(balance*q)
        correction=np.zeros((4,width))
        def visit(node):
            if node.is_terminal():
                return obs[node.name]
            result=1
            for child in node:
                transition=(vectors[None,:,:]*np.exp(rates[:,None,None]*eigen*child.branch_length))@vectors.T/balance
                result=result*(visit(child)@transition.transpose(0,2,1))
            norm=result.max(axis=2)
            correction[:]+=np.log(norm)
            return result/norm[:,:,None]
        parts.append(logsumexp(np.log(visit(tree.root)@p)+correction,axis=0)+np.log(w/4))
    ll=logsumexp(parts,axis=0)
    ref=float(re.search('Log-likelihood of the tree: ([-.0-9]+)',report)[1])
    print(i,model,k,ref,ll[train].sum(),ll[held].sum(),flush=True)
    assert abs(ref-ll[train].sum())<.02
    return [i,model,k,len(held),ref,ll[train].sum(),ll[held].sum()]
if __name__=='__main__':
    rows=[score(i,m,k) for i,m,k in itertools.product([5,4,3,1],["LG","LG+C20"],range(3))]
    save(pd.DataFrame(rows,columns='part model fold sites training recomputed heldout'.split()),data/'family_cv.tsv')
