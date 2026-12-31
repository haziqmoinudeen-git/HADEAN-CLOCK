"""Pair the independent EF reoptimisations with restricted site fits and audit objective interpolation."""
from conditional import *
import sys
def freeze_pilot():
    output=[]
    for seed in range(123411,123431):
        d=root/f'pilot{seed}'
        rpt=(d/'fit.iqtree').read_text()
        tree=Phylo.read(d/'fit.treefile','newick')
        e,t,u,v=measure(tree)
        w=re.findall(r'(?m)^\s+\d+\s+LG\+\S+\s+1.0000\s+([0-9.]+)',rpt)
        assert len(w)==61
        ll=float(re.search('Log-likelihood of the tree: ([-.0-9]+)',rpt)[1])
        cpu=float(re.search('Total CPU time used:\\s*([.0-9]+)',(d/'fit.log').read_text())[1])
        shape=float(re.search('Gamma shape alpha: (.*)',rpt)[1])
        values=(d/'seq').read_text().splitlines()[1::2]
        p=np.array([sum(x.count(a) for x in values) for a in letters])
        output.append([seed,e,t,u,v,e/(2*v),ll,shape,','.join(w),','.join(map(str,p/p.sum())),digest(d/'seq'),digest(d/'fit.treefile'),cpu,'successful'])
    save(pd.DataFrame(output,columns='seed edge copy1 copy2 pooled R lnL alpha weights frequencies sample_hash tree_hash cpu_s status'.split()),data/'EF_C60_pilot.tsv')
def pilot():
    b=pd.read_table(tables/'S35.tsv')
    study=b.query("part==2 and model=='LG+C60'").head(20)
    d=read('EF_C60_pilot').merge(study,on='seed',suffixes=['','_restricted'])
    assert len(d)==20
    d['gap']=d.R-d.R_restricted
    save(d,tables/'S39.tsv')
    print('paired',d.R.corr(d.R_restricted),d.gap.abs().median(),d.gap.max(),d.gap.min(),d.cpu_s.median(),d.cpu_s.sum())
def inspect_bootstrap():
    out=[]
    for part,k in [(2,60),(1,60),(3,60),(4,60),(5,40),(5,60)]:
        prm,t,obs,train,hold=read_fit(part,k,-1)
        z=pd.read_table(root/f'conditional_{part}_{k}.tsv')
        for q in [.025,.5,.975]:
            r=z.loc[(z.R-z.R.quantile(q)).abs().idxmin()]
            exact=surface(prm,t,obs,[r.multiplier],np.array([r.edge]))[0,0]@weights(part,int(r.seed),len(train))
            out.append([part,models[k],r.seed,q,r.lnL,exact,exact-r.lnL])
            print(out[-1],flush=True)
    save(pd.DataFrame(out,columns='part model seed quantile estimated direct error_nats'.split()),data/'draw_checks.tsv')
if __name__=='__main__':
    if 'archive' in sys.argv:
        freeze_pilot()
        inspect_bootstrap()
    pilot()
