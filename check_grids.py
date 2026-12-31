"""Re-evaluate interpolated objective values for actual percentile-near replicates."""
from conditional import *
def confirm():
    d=read('draw_checks')
    active=read('profile_panel').query('fold<0')
    for (i,name),group in d.groupby(['part','model']):
        p=active[(active.part==i)&(active.model==name)].iloc[0].to_dict()
        seq,cols,_=inputs(i,-1)
        _,obs=observe(seq,cols)
        tree=Phylo.read(p['tree'],'newick')
        z=pd.read_table(tables/'S35.tsv')
        for r in group.itertuples():
            row=z[(z.seed==r.seed)&(z.part==i)&(z.model==name)].iloc[0]
            actual=surface(p,tree,obs,[row.multiplier],np.array([row.edge]))[0,0]@weights(i,int(r.seed),len(cols))
            assert abs(actual-r.direct)<.001
            print(i,name,r.seed,'direct',float(actual),'deviation',float(actual-row.lnL),flush=True)
if __name__=='__main__':confirm()
