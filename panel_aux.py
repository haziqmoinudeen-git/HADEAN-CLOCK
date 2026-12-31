"""Derive interpretation checks from the stored likelihood panel and paired observations."""
from comparison_tables import *
def additional():
    b=pd.read_table(tables/'S35.tsv')
    f=pd.read_table(tables/'S33.tsv')
    q=pd.read_table(tables/'S36.tsv')
    n=read('profile_panel')
    n['gamma_categories']=4
    n['exchangeabilities']='LG'
    n['weights_sum']=n.weights.map(lambda s:np.fromstring(s,sep=',').sum())
    n['nonzero_components']=n.weights.map(lambda s:np.count_nonzero(np.fromstring(s,sep=',')))
    n['review']='empirical first profile (F), followed by fixed profiles in IQ-TREE order'
    n['branch_rule']='independent optimisation on supplied tree'
    n['conditional']='yes'
    n['site_roles']='S30'
    n['heldout']='S31'
    n['weights_precision']='report rounded, normalised to unit sum'
    emit('S34',n.drop(columns=['site_scores','heldout_sites']))
    pilot=read('EF_C60_pilot').merge(b.query('part==2 and model=="LG+C60"'),on='seed',suffixes=['','_restricted'],validate='one_to_one')
    pilot['gap']=pilot.R-pilot.R_restricted
    emit('S39',pilot)
    emit('S40',read('draw_checks'))
    emit('S41',read('excluded_rate_records'))
    x=read('EF_bootstrap_expanded')
    legacy=[(2,x.rho)]
    legacy+=[(j,g.R) for j,g in read('refit_boot').groupby('part')]
    intervals=[]
    for part,v in legacy:
        z=q[(q.part==part)&(q.model=='LG')].iloc[0]
        lo,hi=v.quantile([.025,.975])
        intervals.append([part,parts[part],len(v),z.R,lo,hi,z.lower,z.upper])
    emit('S42',pd.DataFrame(intervals,columns='part family historical_reps LG branchLow branchHigh conditionalLow conditionalHigh'.split()))
    head=q[q.primary].copy()
    head['old']=head.part.map({2:'LG+C60',1:'LG+C20',3:'LG+C20',4:'LG+C20',5:'LG+C20'})
    head['oldR']=[f[(f.part==r.part)&(f.model==r.old)].R.item() for r in head.itertuples()]
    head['LG']=head.part.map(q[q.model=='LG'].set_index('part').R)
    head['C60']=head.part.map(q[q.model=='LG+C60'].set_index('part').R)
    head['oldRate']=head.oldR*4200/130
    head['newRate']=head.R*4200/130
    head['delay50']=head.R*4200/80
    head['delay100']=head.R*4200/30
    head['age10']=4200+head.R*420
    head['age50']=4200+head.R*84
    head['primaryRank']=head.R.rank(ascending=False).astype(int)
    head['commonRank']=head.C60.rank(ascending=False).astype(int)
    emit('S43',head.sort_values('primaryRank'))
    checks=[]
    for j in [1,2,3,4,5]:
        for mod in models.values():
            path=f.query('part==@j and model==@mod').tree.item()
            t=Phylo.read(path,'newick')
            tips={v.name for v in t.get_terminals()}
            domain=read('sequence_manifest')
            rec=domain[domain.family==parts[j]]
            assert set(rec.tip)==tips
            allsets=[{v.name for v in node.get_terminals()} for node in t.get_nonterminals()]
            for key,group in rec.groupby(['copy','side']):
                names=set(group.tip)
                difference=min(min(len(s^names),len(tips)-len(s^names)) for s in allsets)
                checks.append([j,parts[j],mod,*key,len(names),difference,path])
    emit('S44',pd.DataFrame(checks,columns='part family model copy side n mismatch tree'.split()))
    print('selected', head[['part','model','R','oldR','newRate','age10']].round(5).to_string(index=False))
    print('pilot',len(pilot),pilot.gap.abs().median(),pilot.R.corr(pilot.R_restricted))
    print('error', read('draw_checks').error_nats.abs().max())
    print('splits',sum(v[6] for v in checks))
if __name__=='__main__':
    additional()
