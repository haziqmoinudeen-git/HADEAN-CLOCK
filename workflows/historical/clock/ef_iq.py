"""Run from project root using IQ-TREE 1.6.12 serial build."""
from pathlib import Path
from Bio import Phylo
from io import StringIO
import tempfile, subprocess,sys,shutil,csv,re,statistics
from collections import Counter
D=Path('software/LUCA-divtimes')
A=next(D.glob('00*/01*/ind_aln/*EF*'))
P=D/'01_PAML/01_CODEML/out_CODEML/Hessian_part/2/prepare_codeml'
raw={r.split()[0]:r.split()[1] for r in A.read_text().splitlines()[2:] if r.strip()}
patterns=[r.split() for r in (P/'tmp0001.txt').read_text().splitlines()[2:] if r.strip()]
counts=list(map(int,sum(patterns[246:],[])))
assert [x[0] for x in patterns[:246]]==list(raw)
assert Counter(zip(*raw.values()))==Counter(dict(zip(zip(*[''.join(r[1:]) for r in patterns[:246]]),counts)))
seq={n:r for n,r in raw.items() if r.strip('-')}
def prep(a):
    t=Phylo.read(StringIO((P/'tmp0001.trees').read_text().splitlines()[2]),'newick')
    for n in raw.keys()-a.keys(): t.prune(n)
    return t
def score(t):
    # unrooted, collect distances from endpoints of the sole 1/2 split via graph
    g={c:{} for c in t.find_clades()}
    for c in g:
        for d in c:
            g[c][d]=g[d][c]=d.branch_length
    def dist(c,p,l=0):
        if c.is_terminal(): yield c.name,l
        for d,k in g[c].items():
            if d!=p:yield from dist(d,c,l+k)
    matches=[]
    for c in g:
        for d,k in g[c].items():
            a=dict(dist(c,d)); b=dict(dist(d,c))
            if all(n.endswith('_1') for n in a) and all(n.endswith('_2') for n in b):
                matches.append((k,a,b))
    (k,a,b),=matches
    m=statistics.mean((a|b).values())
    return [k,m,k/(2*m),statistics.mean(a.values()),statistics.mean(b.values())]
def run(model,filtering,seed=127731):
    out=Path('runs/EF_iq')/(model+'_'+filtering)
    out.mkdir(exist_ok=True,parents=True)
    a=seq.copy()
    if filtering=='paired':
        a={n:r for n,r in seq.items() if n[:-1]+str(3-int(n[-1])) in seq}
    if filtering=='shared80':
        def passed(c):
            return all(statistics.mean(v!='-' for n,v in zip(seq,c) if n.endswith(i))>=.8 for i in '12')
        a=dict(zip(a,map(''.join,zip(*(c for c in zip(*a.values()) if passed(c))))))
    with tempfile.TemporaryDirectory(dir=None) as tmp:
        w=Path(tmp)
        (w/'aln.fa').write_text(''.join('>'+n+'\n'+r+'\n' for n,r in a.items()))
        Phylo.write(prep(a),w/'topo','newick',plain=True)
        cmd=[sys.argv[1],'-s','aln.fa','-te','topo','-m',model,'-seed',str(seed),'-keep-ident','-pre','fit']
        with (out/'console').open('w') as f:
            code=subprocess.call(['/usr/bin/time','-f','%e\t%U\t%S\t%M\t%x','-o','stats']+cmd,cwd=w,stdout=f,stderr=f)
        for fn in ['stats','fit.treefile','fit.iqtree','topo']:
            if (w/fn).exists():shutil.copy(w/fn,out/fn)
        size=sum(f.stat().st_size for f in w.iterdir())
        with open('results/EF_iq_resources.tsv','a') as f:
            print(model,filtering,seed,(w/'stats').read_text().strip(),size,sep='\t',file=f)
        if not code:
            ll=float(re.search(r'Log-likelihood of the tree:\s*([-0-9.]+)',(out/'fit.iqtree').read_text())[1])
            row=[model,filtering,len(a),len(next(iter(a.values()))),ll,*score(Phylo.read(out/'fit.treefile','newick'))]
            print(row,flush=True)
            with open('results/EF_iq.tsv','a') as f: print(*row,sep='\t',file=f)
if __name__=='__main__':
    Path('results/EF_iq.tsv').write_text('model\tfilter\ttips\tsites\tlnL\tpre_total\tpost\trho\tmean1\tmean2\n')
    Path('results/EF_iq_resources.tsv').write_text('model\tfilter\tseed\twall_s\tuser_s\tsystem_s\tpeak_KiB\texit\twork_bytes\n')
    for m,f in [('LG+F+G4','full'),('LG+F+G4','shared80'),('LG+F+G4','paired'),('WAG+F+G4','full'),('LG+C20+F+G4','full')]:run(m,f)
