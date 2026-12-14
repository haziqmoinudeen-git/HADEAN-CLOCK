"""Run from project root. Diagnostic executable and MCMC outputs in a temporary directory."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import csv,math,subprocess as sp,tempfile,re,io,hashlib,gzip
import numpy as np
from Bio import Phylo
src=Path('software/paml/src').resolve()
repo=Path('software/LUCA-divtimes')
results=Path('results')
probe=r'''
   static double raw_input[2*NS];
'''
dump=r'''
   {
       FILE *fp=fopen("probe","a");
       fprintf(fp,"L %d %.17g %.17g\n",locus+1,lnL,cJC);
       for(int t=0;t<tree.nnode;t++)
           fprintf(fp,"%d %d %d %s %.17g\n", t,nodes[t].father,nodes[t].ibranch,
               nodes[t].nson?"-":com.spname[t],nodes[t].ibranch<0?0.:raw_input[nodes[t].ibranch]);
       fclose(fp);
   }
'''
def build(d):
    code=(src/'mcmctree.c').read_text()
    for target,extra in [('/* construct branch lengths */',probe),('if (data.transform == LOG_B) {         /* logarithm transform, MLE not transformed */','raw_input[ib]=z[ib];\n'),('lnL = lnLTaylor(nb, z, g, H);',dump),('printf("\\nlnL0 = %9.2f\\n", lnL);','exit(0);')]:
        assert code.count(target)==1
        code=code.replace(target,extra+target if 'logarithm' in target else target+extra)
    # For the old strict clock only, replay its logged initial rate.
    code=code.replace('lnL = lnpData(data.lnpDi);\n   printf("\\nlnL0','if(getenv("REPLAY_MU")) data.rgene[0]=atof(getenv("REPLAY_MU"));\n   lnL = lnpData(data.lnpDi);\n   printf("\\nlnL0')
    (d/'probe.c').write_text(code)
    sp.run(['cc','-O3','-Wno-unused-result','-I',src,d/'probe.c',src/'tools.o','-lm','-o',d/'audit'],check=True)
def splits(tree):
    tips=frozenset(t.name for t in tree.get_terminals())
    assert len(tips)==246
    return [frozenset(t.name for t in node.get_terminals()) for node in list(tree.find_clades())[1:]]
def ident(x):
    return hashlib.sha256(' '.join(sorted(x)).encode()).hexdigest()[:16]
def load(path,kind):
    blocks=re.split(r'(?m)^\s*246\s*$',path.read_text())[1:]
    assert len(blocks)==(5 if kind=='five' else 1)
    for i,block in enumerate(blocks,1):
        a=[line.strip() for line in block.splitlines() if line.strip()]
        tree=Phylo.read(io.StringIO(a[0]),'newick')
        sets=splits(tree)
        if kind=='five':
            p=next(repo.rglob(f'in_p{i}.BV'))
            assert block.strip()==p.read_text().split('246',1)[1].strip()
        b,g=[np.fromstring(x,sep=' ') for x in a[1:3]]
        assert a[3]=='Hessian'
        H=np.loadtxt(a[4:])
        assert len(sets)==len(set(sets))==b.size==g.size==489 and H.shape==(489,489)
        assert np.isfinite(H).all() and np.isfinite(b+g).all()
        assert np.array_equal(b,[n.branch_length for n in list(tree.find_clades())[1:]])
        e=np.linalg.eigvalsh(H)
        c=.95
        u=np.array([2*math.asin(math.sqrt(c-c*math.exp(-x/c))) for x in b])
        sin=np.array([math.sin(x/2) for x in u])
        cos=np.array([math.cos(x/2) for x in u])
        J=sin*cos/(1-sin*sin/c)
        J2=(cos*cos-sin*sin)/2/(1-sin*sin/c)+J*J/c
        M=H*np.outer(J,J)+np.diag(g*J2)
        assert np.array_equal(H,H.T)
        f=np.linalg.eigvalsh(M)
        validation.append([kind,i,len(tree.get_terminals()),len(sets),g.size,H.shape,','.join(str(n.count_terminals()) for n in tree.root.clades),','.join(str(n.branch_length) for n in tree.root.clades),sum(b==0),sum(b<1e-5),max(b),abs(g).max(),abs(H).max(),abs(H-H.T).max(),e.min(),e.max(),sum(e>1e-8),np.max(abs(e))/np.min(abs(e)) if not (e==0).any() else 'inf',f.min(),f.max(),abs(M).max(),hashlib.sha256(''.join(map(ident,sets)).encode()).hexdigest()])
        for k,s in enumerate(sets):
            edges.append([kind,i,k+1,ident(s),len(s),','.join(sorted(s)),b[k],g[k],H[k,k],J[k],M[k,k]])
        yield sets,b,g,H,u,J,M
def state(d,run):
    base=Path('runs')/('pilot_base' if run=='published_ILN' else run)
    for f in ('aln.phy','tree.tree','lg.dat','in.BV'):
        p=d/f
        p.unlink(missing_ok=True)
        p.symlink_to((base/f).resolve())
    ctl=(base/'mcmctree.ctl').read_text()
    seed=int((base/'SeedUsed').read_text())
    if run=='published_ILN':
        ctl=ctl.replace('clock = 3','clock = 2')
    (d/'mcmctree.ctl').write_text(ctl.replace('seed = -1',f'seed = {seed}'))
    (d/'probe').unlink(missing_ok=True)
    env=os.environ.copy()
    env.pop("REPLAY_MU",None)
    if run=='test_strict_r20':
        env["REPLAY_MU"]=(base/'run.log').read_text().split('Initial parameters (np = 246):')[1].strip().splitlines()[0].split()[-1]
    out=sp.check_output([d/'audit'],env=env,cwd=d,stderr=sp.STDOUT,timeout=30).decode(errors='replace')
    total=float(re.search('lnL0 = +([-0-9.]+)',out)[1])
    if run!='published_ILN':
        prior=float(re.search('lnL0 = +([-0-9.]+)',(base/'run.log').read_text(errors='replace'))[1])
        print(run,prior,total)
        assert prior==total
    data=iter((d/'probe').read_text().splitlines())
    s=0
    for line in data:
        _,i,ln,c=line.split()
        assert float(c)==.95
        rows=[next(data).split() for _ in range(491)]
        tips={r[3] for r in rows if r[3]!='-'}
        assert len(tips)==246
        desc=[set() for _ in rows]
        for j,_,_,name,_ in rows:
            if name=='-':continue
            j=int(j)
            while j>=0:
                desc[j].add(name)
                j=int(rows[j][1])
        branch=sorted((int(r[2]),desc[int(r[0])],float(r[4])) for r in rows if int(r[2])>=0)
        assert [r[0] for r in branch]==list(range(489))
        kind='concat' if run=='test_strict_r20' else 'five'
        sets,b,g,H,u,J,M=blocks[kind][int(i)-1]
        assert all(t==a or tips-t==a for (_,t,_),a in zip(branch,sets))
        x=np.array([r[2] for r in branch])
        checks=[(run,x),('MLE',b),('MLE_plus_1e-6',b+1e-6)]
        for j in np.flatnonzero(b==50):
            tip,=sets[j]
            alignment=next(repo.glob(f'00*/01*/ind_aln/*_p{i}.phy'))
            line,=[a for a in alignment.read_text().splitlines() if a.startswith(tip+' ')]
            assert set(line.split()[1])=={'-'} and len(line.split()[1])==int(alignment.read_text().split()[1])
            probe=b.copy()
            probe[j]=x[j]
            checks.append(('only_gap_tip_changed',probe))
        for name,v in checks:
            if name!=run and run not in ('published_ILN','test_strict_r20'):continue
            z=np.array([2*math.asin(math.sqrt(.95-.95*math.exp(-t/.95))) for t in v])-u
            term=z*(g*J+.5*(M@z))
            k=abs(term).argmax()
            ll=term.sum()
            if name==run:
                assert np.isclose(ll,float(ln),rtol=1e-10)
                s+=float(ln)
                vectors.extend([[name,i,j+1,ident(sets[j]),v[j],z[j],term[j]] for j in range(489)])
            states.append([name,kind,i,seed if name==run else '-',ll,ln if name==run else '-',k+1,ident(sets[k]),len(sets[k]),b[k],v[k],M[k,k],term[k],sum(np.delete(term,k))])
    assert abs(s-total)<.02
def table(path,header,rows):
    with (gzip.open if path.endswith('.gz') else open)(results/path,'wt') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)
validation,edges,states,vectors=[],[],[],[]
blocks={k:list(load(Path('runs')/v/'in.BV',k)) for k,v in [('five','pilot_base'),('concat','test_strict_r20')]}
table('likelihood_input_validation.tsv','BV partition taxa branches gradient_n H_shape root_counts root_lengths n_zero n_lt1e-5 max_b absmax_g absmax_H asymmetry eigen_min eigen_max n_eigen_gt1e-8 spectral_condition transformed_min transformed_max transformed_absmax ordered_split_SHA256',validation)
table('likelihood_partition_diagnostics.tsv','BV partition branch_1based split_id n names b g Hii db_du transformed_Hii',edges)
with tempfile.TemporaryDirectory(dir=os.getenv('TMPDIR')) as tmp:
    d=Path(tmp)
    build(d)
    for run in ('published_ILN','pilot_base','test_min6','test_strict_r20'):
        state(d,run)
table('likelihood_state_comparisons.tsv','state BV partition seed python_lnL PAML_lnL dominant_branch_1based split_id n MLE proposed transformed_Hii dominant_term rest',states)
table('likelihood_vectors.tsv.gz','state partition branch_1based split_id b z contribution',vectors)
