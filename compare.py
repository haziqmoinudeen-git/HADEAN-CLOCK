"""Collect the conditional fixed-tree panel incrementally from IQ-TREE reports."""
from predict import *
from io import StringIO
import sys
from datetime import datetime
parts={j+1:v for j,v in enumerate(read("pre_luca_branch_lengths").family.iloc[:5])}
models={k:'LG'+(f'+C{k}' if k else '') for k in [0,10,20,40,60]}
old=Path(os.getenv('EF_FITS','external/legacy'))
def getdir(i,k,f):
    if i==2 and not (k==10 and f>=0):
        if f>=0:
            return old/'research2'/f'{models[k].split("+")[-1]}fold{f}'
        return old/'EF_iq'/(models[k]+'+F+G4_full') if k in [0,20] else old/'research2'/f'C{k}'
    return root/(f'{i}_{models[k]}' if f<0 else f'cv_{i}_{models[k]}_{f}')
def inputs(i,f):
    src=root/f'{i}_LG'
    lines=(src/'seq').read_text().splitlines()
    assert len(lines)%2==0
    seq=dict(zip([n[1:] for n in lines[::2]],lines[1::2]))
    width=len(lines[1])
    assert len(set(map(len,seq.values())))==1
    held=np.sort(np.random.default_rng(67231).permutation(width)[f::3]) if f>=0 else np.array([],int)
    tr=np.setdiff1d(np.arange(width),held)
    return seq,tr,held
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def splitset(tree):
    allnames=frozenset(t.name for t in tree.get_terminals())
    return {frozenset((x,allnames-x)) for n in tree.get_nonterminals() if (x:=frozenset(v.name for v in n.get_terminals()))!=allnames}
def observe(seq,train):
    array=np.array([list(v) for v in seq.values()])
    counts=np.array([(array[:,train]==x).sum() for x in letters],float)
    p=counts/counts.sum()
    states={}
    for name,row in zip(seq,array):
        mask=(row[:,None]==letters).astype(float)
        mask[mask.sum(axis=1)==0]=1
        states[name]=mask
    return p,states
def read_fit(i,k,f):
    d=getdir(i,k,f)
    seq,tr,held=inputs(i,f)
    src=root/f'{i}_LG'
    report=(d/'fit.iqtree').read_text()
    log=(d/('fit.log' if (d/'fit.log').is_file() else 'console')).read_text()
    command=re.search('Command: (.*)',log)[1].split()
    assert command[command.index('-m')+1]==models[k]+'+F+G4'
    assert '-te' in command and '-keep-ident' in command
    inputfile=(d/command[command.index('-s')+1])
    fixed=(d/command[command.index('-te')+1])
    if not inputfile.exists() and i==2 and f==-1:
        inputfile=src/'seq'
    if not fixed.exists() and i==2 and f==-1:
        fixed=d/'topo'
    lines=inputfile.read_text().splitlines()
    actual=dict(zip([n[1:] for n in lines[::2]],lines[1::2]))
    assert actual=={n:''.join(np.asarray(list(s))[tr]) for n,s in seq.items()},(i,k,f,inputfile)
    tree=Phylo.read(d/'fit.treefile','newick')
    assert {v.name for v in tree.get_terminals()}==set(seq)
    assert splitset(tree)==splitset(Phylo.read(src/'tree','newick'))==splitset(Phylo.read(fixed,'newick'))
    shape=float(re.search('Gamma shape alpha: (.*)',report)[1])
    weights=np.array(re.findall(r'(?m)^\s+\d+\s+LG\+\S+\s+1.0000\s+([0-9.]+)',report),float)
    if k==0:
        assert not weights.size
        weights=np.ones(1)
    assert len(weights)==k+1 and shape>0 and abs(weights.sum()-1)<.003
    weights/=weights.sum()
    freq,obs=observe(seq,tr)
    assert max(abs(np.array(re.findall(r'pi\(.\) = ([0-9.]+)',report),float)-freq))<.0002
    ref=float(re.search('Log-likelihood of the tree: ([-.0-9]+)',report)[1])
    e,a,b,p=measure(tree)
    record=dict(part=i,family=parts[i],model=models[k],fold=f,spec=models[k]+'+F+G4',seed=int(command[command.index('-seed')+1]),trainingN=len(tr),testN=len(held),alpha=shape,weights=','.join(map(str,weights)),frequencies=','.join(map(str,freq)),edge=e,post1=a,post2=b,pooled=p,R=e/(2*p),lnL=ref,alignment=digest(src/'seq'),topology=digest(src/'tree'),training_hash=digest(inputfile),tree_hash=digest(d/'fit.treefile'),report_hash=digest(d/'fit.iqtree'),version=log.splitlines()[0].replace(' multithread',''),cpu_s=float(re.search(r'Total CPU time used:\s*([.0-9]+)',log)[1]),command=' '.join(['iqtree']+command[1:]),status='retained' if i==2 and (k!=10 or f<0) or i!=2 and k<=20 and k!=10 else 'new')
    return record,tree,obs,tr,held
def components(record):
    shape=record['alpha']
    rates=4*np.diff(gammainc(shape+1,gammaincinv(shape,np.linspace(0,1,5))))
    weights=np.fromstring(record['weights'],sep=',')
    freq=np.fromstring(record['frequencies'],sep=',')
    for j,w in enumerate(weights):
        if w==0:continue
        p=profiles[f'C{len(weights)-1}pi{j}'] if j else freq
        q=(exchange+exchange.T)*p
        q-=np.diag(q.sum(1))
        q/=-p@q.diagonal()
        balance=np.sqrt(p[:,None]/p[None,:])
        eigen,vectors=np.linalg.eigh(balance*q)
        yield j,w,p,balance,eigen,vectors,rates
def prune(tree,obs,record):
    """Predict from an already optimised training array; integrate before taking logs."""
    width=next(iter(obs.values())).shape[0]
    total=np.full(width,-np.inf)
    for j,w,p,balance,eigen,vectors,rates in components(record):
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
        total=np.logaddexp(total,logsumexp(np.log(visit(tree.root)@p)+correction,axis=0)+np.log(w/4))
    return total
def score_one(i,k,f):
    record,tree,obs,tr,held=read_fit(i,k,f)
    dest=root/f'measured_{i}_{k}_{f}.json'
    if dest.exists():
        saved=json.loads(dest.read_text())
        assert saved['tree_hash']==record['tree_hash'] and saved['training_hash']==record['training_hash']
        return saved
    if f>=0:
        ll=prune(tree,obs,record)
        record.update(training_check=float(ll[tr].sum()),test=float(ll[held].sum()),heldout_sites=','.join(map(str,held+1)),site_scores=','.join(map(str,ll[held])))
        delta=abs(record['training_check']-record['lnL'])
        assert np.isfinite(ll).all() and delta<.1,(i,k,f,delta)
        print(i,k,f,round(delta,6),record['test'],flush=True)
    dest.write_text(json.dumps(record))
    return record
def collect():
    for i,k,f in itertools.product([2,5,4,1,3],models,[-1,0,1,2]):
        d=getdir(i,k,f)
        if (d/'fit.treefile').exists() and (d/'fit.iqtree').exists():
            score_one(i,k,f)
if __name__=='__main__':
    collect()
