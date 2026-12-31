"""Consolidate and select profiles after all folds. Rounded report precision is accounted for explicitly."""
from analysis import *
parts={n+1:label for n,label in enumerate(read("pre_luca_branch_lengths").family.iloc[:5])}
models={k:'LG'+(f'+C{k}' if k else '') for k in [0,10,20,40,60]}
def inputs(i,f):
    width=int(read("refits").query("part==@i and arm=='LG'").sites.item())
    held=np.sort(np.random.default_rng(67231).permutation(width)[f::3]) if f>=0 else np.array([],int)
    return width,np.setdiff1d(np.arange(width),held),held


def emit(name,df):
    save(df,tables/(name+'.tsv'))
def collect_panel():

    records=read('profile_panel').to_dict('records')
    panel=pd.DataFrame(records)
    assert len(panel)==100 and not panel.duplicated(["family","model","fold"]).any()
    order=['part','model','fold']
    panel=panel.sort_values(order)
    full=panel.query('fold<0').copy()
    test=panel.query('fold>=0').copy()
    evidence=[]
    for rec in panel.itertuples():
        if rec.fold<0:
            continue
        assert len(np.fromstring(rec.weights,sep=','))==1+next(k for k,v in models.items() if rec.model==v)
        assert np.isclose(np.fromstring(rec.weights,sep=',').sum(),1)
        assert np.isclose(np.fromstring(rec.frequencies,sep=',').sum(),1)
    for row in test.itertuples():
        loc=np.fromstring(row.heldout_sites,sep=',',dtype=int)
        score=np.fromstring(row.site_scores,sep=',')
        assert np.allclose(score.sum(),row.test)
        assert len(loc)==row.testN
        evidence.extend(zip([row.part]*len(loc),[row.family]*len(loc),[row.model]*len(loc),[row.fold]*len(loc),loc,score))
    sites=pd.DataFrame(evidence,columns=['part','family','model','fold','site','log_score'])
    assert not sites.duplicated(['part','model','site']).any()
    fs=[]
    for i,fam in parts.items():
        seq,train,_=inputs(i,-1)
        p=sites.query('part==@i')
        assert all(set(sub.site)==set(range(1,len(train)+1)) for _,sub in p.groupby('model'))
        assert (p.groupby('site').fold.nunique()==1).all()
        for fold in range(3):
            _,train,held=inputs(i,fold)
            assert not set(train)&set(held)
            assert (len(train)+len(held))==seq
            fs.extend([[i,fam,fold,j+1,'training' if j in train else 'test'] for j in range(len(train)+len(held))])
    emit('S30',pd.DataFrame(fs,columns='part family fold column role'.split()))
    sites['gainLG']=sites.log_score-sites.groupby(['part','site']).log_score.transform('first')
    emit('S31',sites)
    grp=test.groupby(['family','model'])
    cv=grp[['trainingN','testN','test']].sum().reset_index()
    test['training_error']=test.training_check-test.lnL
    assert np.isfinite(test.test).all() and test.training_error.abs().max()<.02
    test['gainLG']=test.test-test.groupby(['part','fold']).test.transform('first')
    test['per_site']=test.gainLG/test.testN
    emit('S32',test.drop(columns=['heldout_sites','site_scores']))
    info=full.drop(columns=['heldout_sites','site_scores','test','testN','training_check']).merge(cv[['family','model','test','testN']],on=['family','model'],validate='one_to_one')
    assert len(info)==25 and (info.testN==info.trainingN).all()
    info['gainLG']=info.test-info.groupby('part').test.transform('first')
    info['gainPerSite']=info.gainLG/info.testN
    info['deltaR_pp']=100*(info.R-info.groupby('part').R.transform('first'))
    info['equalCopy']=info.edge/(info.post1+info.post2)
    info['withinMax']=info.groupby('part').test.transform('max')-info.test
    info['chosen']=False
    info['largestScore']=info.withinMax==0
    for i,d in info.groupby('part'):
        assert d.model.to_list()==list(models.values())
        pick=d[d.withinMax<=.01*d.testN].index[0]
        info.loc[pick,'chosen']=True
        info.loc[d.index,'justification']='maximum held-out sum' if info.at[pick,'largestScore'] else 'simplest within 0.01 nat per column of maximum'
        target=d.loc[pick,'model']
        site_panel=sites[sites.part==i].pivot(index=['fold','site'],columns='model',values='log_score')
        nearest=d[d.model!=target].nlargest(1,'test').model.item()
        contrast=site_panel[target]-site_panel[nearest]
        for j in d.index:
            rel=site_panel[d.loc[j,'model']]-site_panel['LG']
            info.loc[j,'positive_folds']=sum(rel.groupby(level=0).sum()>0)
            info.loc[j,'selected_vs_alternative']=nearest
            info.loc[j,'selected_fold_wins']=sum(contrast.groupby(level=0).sum()>0)
            info.loc[j,'selected_gain_vs_alternative']=contrast.sum()
    emit('S33',info)
    emit('S34',info.query("chosen").copy())
    save(info,'04_RESULTS/COMPARATIVE_MODELS.tsv')
    print(info.query("chosen")[['family','model','R','gainLG','selected_fold_wins','selected_vs_alternative']])
    print(info.pivot(index='family',columns='model',values='R'))
if __name__=='__main__':
    collect_panel()
