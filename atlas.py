"""Generate paired conditional and inverse rate results from the retained profile panel."""
from comparison_tables import *
def load_draws():
    boot=pd.read_table(data/'profile_draws.tsv.gz')
    assert boot.success.all() and not boot.duplicated(['part','model','seed']).any()
    assert np.allclose(boot.edge/(2*boot.pooled),boot.R)
    return boot
def export_runs():
    frames=[]
    audits=[]
    for i,k in itertools.product(parts,models):
        pre=f'conditional_{i}_{k}'
        t=pd.read_table(Path('external')/(pre+'.tsv'))
        t['family']=parts[i]
        t['key']=f'{i}_{k}_-1'
        frames.append(t)
        rec=json.loads(Path('external',pre+'_audit.json').read_text())
        audits.append({key:value for key,value in rec.items() if key not in ['empirical','weights']})
    save(pd.DataFrame(audits),data/'conditional_audit.tsv')
    pd.concat(frames).to_csv(data/'profile_draws.tsv.gz',sep='\t',index=False,compression={'method':'gzip','compresslevel':6,'mtime':0})
def intervals():
    full=pd.read_table(tables/'S33.tsv')
    boots=load_draws()
    summaries=[]
    batches=[]
    for (i,m),raw in boots.groupby(['part','model'],sort=False):
        row=full[(full.part==i)&(full.model==m)].iloc[0]
        assert len(raw) in [2000,10000] and raw.success.all()
        d=raw.sort_values('seed')
        assert d.seed.tolist()==list(range(123411,123411+len(d)))
        for n in [200,500,1000,2000,5000,10000]:
            if n>len(d):continue
            z=d.head(n)
            lo,med,hi=z.R.quantile([.025,.5,.975])
            batches.append([i,row.family,m,n,lo,med,hi,sum(z.boundary!='none'),z.R.std()])
        lo,med,hi=d.R.quantile([.025,.5,.975])
        summaries.append([i,row.family,m,row.chosen,len(d),row.R,lo,med,hi,d.R.std(),sum(d.boundary=='edge_low'),sum(d.boundary=='edge_high'),sum(d.boundary=='scale'),row.deltaR_pp,row.gainLG,row.gainPerSite,row.equalCopy])
    stats=pd.DataFrame(summaries,columns='part family model primary n R lower median upper sd onFloor onCeiling scaleLimit deltaR_pp gainLG gainPerSite equalCopy'.split())
    stability=pd.DataFrame(batches,columns='part family model n lower median upper at_limit sd'.split())
    assert len(stats)==25 and stats.primary.sum()==5
    emit('S35',boots)
    emit('S36',stats)
    emit('S37',stability)
    emit('S38',read('conditional_audit').fillna({'grid_points':13}))
    return stats
def project():
    stats=intervals()
    old=pd.read_table(tables/'S05.tsv').copy()
    old=old.loc[~old.source.astype(str).str.contains('profiles/')].iloc[:,:14].copy()
    old['model']=old.model.str.replace('LG+','',regex=False)
    ext=[]
    for fit in pd.read_table(tables/'S33.tsv').itertuples():
        tag=fit.model.replace('LG+','')
        if not ((old.family==fit.family)&(old.model==tag)).any():
            ext.append([fit.family,tag,sum(read('sequence_manifest').family==fit.family),fit.edge,fit.post1,fit.post2,fit.pooled,fit.R,fit.equalCopy,fit.edge/(2*fit.post1),fit.edge/(2*fit.post2),fit.tree,np.nan,np.nan])
    allfits=pd.concat([old,pd.DataFrame(ext,columns=old.columns)],ignore_index=True)
    allfits['primary']=False
    allfits['comparison']='historical or sensitivity'
    allfits['interval']='unavailable'
    for r in stats.itertuples():
        where=(allfits.family==r.family)&(allfits.model==r.model.replace('LG+',''))
        assert where.sum()==1 and np.isclose(allfits[where].R.item(),r.R)
        allfits.loc[where,['lower','upper']]=[r.lower,r.upper]
        allfits.loc[where,'primary']=r.primary
        allfits.loc[where,'comparison']='common fixed topology'
        allfits.loc[where,'interval']='paired conditional profile' if r.model!='LG' else 'paired conditional LG'
    allfits['ancestral']=allfits.edge/2
    emit('S05',allfits)
    save(allfits,'04_RESULTS/MASTER_DIVERGENCE_RESULTS.tsv')
    g0=pd.read_table(tables/'S13.tsv').drop_duplicates(['originMa','lucaMa','delayMyr'])[['originMa','lucaMa','delayMyr','windowMyr','status']].copy()
    extra=g0[g0.originMa==4330].copy()
    extra['originMa']=4540
    extra['windowMyr']=extra.originMa-extra.lucaMa-extra.delayMyr
    g0=pd.concat([g0,extra],ignore_index=True).drop_duplicates(['originMa','lucaMa','delayMyr']).sort_values(['lucaMa','originMa','delayMyr'])
    i0=pd.read_table(tables/'S14.tsv').drop_duplicates(['lucaMa','assumedFold'])[['lucaMa','assumedFold']]
    g=allfits[['family','model','primary','interval','R','lower','upper']].merge(g0,how='cross')
    i=allfits[['family','model','primary','interval','R','lower','upper']].merge(i0,how='cross')
    for col,x,y in [('R','fold','requiredMyr'),('lower','low','lowMyr'),('upper','high','highMyr')]:
        g[x]=g[col]*g.lucaMa/g.windowMyr.where(g.windowMyr>0)
        i[y]=i[col]*i.lucaMa/i.assumedFold
    i['duplicationMa']=i.lucaMa+i.requiredMyr
    i['lowAgeMa']=i.lucaMa+i.lowMyr
    i['highAgeMa']=i.lucaMa+i.highMyr
    i['preEarth']=i.duplicationMa>4540
    assert not g.duplicated(['family','model','originMa','lucaMa','delayMyr']).any()
    assert not i.duplicated(['family','model','lucaMa','assumedFold']).any()
    for item,number,target in [(g,13,'ACCELERATION'),(i,14,'INVERSE')]:
        emit(f'S{number}',item)
        save(item,f'04_RESULTS/{target}.tsv')
    key=json.loads(Path('09_HANDOVER/KEY_NUMBERS.json').read_text())
    def serial(d):
        return json.loads(d.to_json(orient='records',double_precision=15))
    key.update(divergence=serial(allfits),grid=serial(g),inverse=serial(i),primary=serial(stats.query("primary")),comparative=serial(stats),selection='Highest held-out sum in nats. Smallest model within 0.01 nats per column of the maximum.',chronologies=serial(read('scenarios')),observations=serial(read('rates')),heldoutAll=serial(pd.read_table(tables/'S33.tsv')[['family','model','lnL','test','gainLG','gainPerSite','chosen','edge','post1','post2','pooled','R','tree','report_hash']]),uncertainty='Paired conditional site 95% range. Fixed copy shape, mixture, gamma and topology. S35 and S36.',provenance={'training':'S32','profiles':'S34','paired':'S35','interval':'S36','bounds':'S37','source':'S20','primary':'S34 and S36 primary flags','columns':'S30','benchmark':'S15'})
    key['benchmarks']=key['observations']
    Path('09_HANDOVER/KEY_NUMBERS.json').write_text(json.dumps(key,allow_nan=False,ensure_ascii=False,separators=(',',':')))
    print(stats.query('primary')[['family','model','n','R','lower','upper','onFloor','onCeiling']].round(6))
    print(g.query('primary and originMa==4330 and lucaMa==4200 and delayMyr==0')[['family','fold','low','high']].round(4))
    print('rows',len(g),len(i),'incompatible',g.fold.isna().sum())
if __name__=='__main__':
    collect_panel()
    project()
