"""Cold source test without original working directories or IQ-TREE output files."""
from compare import *
def independent():
    test=read('profile_panel')
    topologies={}
    for rec in test.itertuples(index=False):
        d=rec._asdict()
        aln=root/f'{rec.part}_LG'
        seq,train,held=inputs(rec.part,rec.fold)
        empirical,obs=observe(seq,train)
        assert np.allclose(empirical,np.fromstring(rec.frequencies,sep=','),rtol=0,atol=1e-11)
        assert np.allclose(np.fromstring(rec.weights,sep=',').sum(),1)
        assert digest(Path(rec.tree))==rec.stored_hash
        t=Phylo.read(rec.tree,'newick')
        assert splitset(t)==topologies.setdefault(rec.part,splitset(t))
        ll=prune(t,obs,d)
        assert abs(ll[train].sum()-rec.lnL)<.02,(rec.family,rec.model,rec.fold,ll[train].sum()-rec.lnL)
        if rec.fold>=0:
            assert np.allclose(np.fromstring(rec.site_scores,sep=','),ll[held],rtol=0,atol=.0005)
            assert np.allclose(rec.test,ll[held].sum(),rtol=0,atol=.01)
        print(rec.part,rec.model,rec.fold,float(ll[train].sum()-rec.lnL),flush=True)
if __name__=='__main__':independent()
