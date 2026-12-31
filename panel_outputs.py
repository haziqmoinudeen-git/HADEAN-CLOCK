"""Source rows for all comparative claims and optional bootstrap validation."""
from panel_aux import *
from scipy.special import gammainc,gammaincinv
def extend():
    additional()
    q=pd.read_table(tables/'S36.tsv')
    b=pd.read_table(tables/'S35.tsv')
    primary=pd.read_table(tables/'S43.tsv')
    grid=pd.read_table(tables/'S13.tsv')
    inverse=pd.read_table(tables/'S14.tsv')
    domains=read('sequence_manifest')
    # Quantile-transformed summaries are equivalent to transforming each positive draw.
    extra=grid.query('originMa==4330 and lucaMa==4200 and primary or originMa==4360 and lucaMa==4200 and primary')
    col=['family','model','originMa','lucaMa','delayMyr','windowMyr','status','fold','low','high']
    emit("S45",extra[col])
    cols=['family','model','lucaMa','assumedFold','requiredMyr','lowMyr','highMyr','duplicationMa','lowAgeMa','highAgeMa','preEarth']
    emit('S46',inverse.query('primary and lucaMa==4200')[cols])
    rec=read('profile_panel')
    treecheck=[]
    for recx in rec.itertuples():
        tree=Phylo.read(recx.tree,'newick')
        E,a,u,p=measure(tree)
        assert abs(E/(2*p)-recx.R)<1e-7
        assert set(x.name for x in tree.get_terminals())==set(domains[domains.family==recx.family].tip)
        ww=np.fromstring(recx.weights,sep=',')
        mixture=int(recx.model.split('C')[-1]) if 'C' in recx.model else 0
        assert len(ww)==mixture+1 and recx.spec==recx.model+'+F+G4'
        shape=recx.alpha
        gamma=4*np.diff(gammainc(shape+1,gammaincinv(shape,np.linspace(0,1,5))))
        treecheck.append([recx.part,recx.family,recx.model,recx.fold,recx.alpha,*gamma,mixture,len(ww),sum(ww>0),min(ww),max(ww),ww[0],1/(ww**2).sum(),'boundary' if any(ww<=1e-5) else 'interior',E,p,E/(2*p),recx.tree])
    emit('S47',pd.DataFrame(treecheck,columns='part family model fold alpha gamma1 gamma2 gamma3 gamma4 C classCount active minWeight maxWeight empiricalWeight effectiveProfiles diagnostic edge pooled R tree'.split()))
    values=[]
    for item in q.itertuples():
        for pos in ['origin','end']:
            slab=b[(b.part==item.part)&(b.model==item.model)]
            z=slab.head(2000) if pos=='origin' else slab.tail(2000)
            values.append([item.part,item.family,item.model,pos,z.seed.min(),z.seed.max(),z.R.quantile(.025),z.R.quantile(.975),z.R.median(),(z.boundary!='none').sum(),len(z)])
    emit('S48',pd.DataFrame(values,columns='part family model block startSeed endSeed lower upper median bounds n'.split()))
    notes=[]
    for k in [0,10,20,40,60]:
        m=models[k]
        match=rec[(rec.model==m)&(rec.fold<0)]
        notes.append([m,m+'+F+G4','LG',1+k,('training empirical' if k==0 else 'training empirical and fixed C profiles'),'fixed' if k==0 else 'ML optimised','four equal-probability discrete gamma categories with mean relative rate 1','separate ML per train file','shared unweighted topology only','https://doi.org/10.1093/molbev/msn067','https://doi.org/10.1093/bioinformatics/btn445','https://www.iqtree.org/doc/Substitution-Models'])
    emit('S49',pd.DataFrame(notes,columns='model spec exchangeability profiles frequencies profile_weights ASRV optimisation shared LGdoi mixtureDOI reference'.split()))
    save(pd.DataFrame(notes,columns='model spec exchangeability profiles frequencies profile_weights ASRV optimisation shared LGdoi mixtureDOI reference'.split()),data/'substitution_specs.tsv')
    key=json.loads(Path('09_HANDOVER/KEY_NUMBERS.json').read_text())
    key.update(oldLG95=key['LG95'],legacyHeldout=key['heldout'])
    key['heldout']['C10']=rec.query("part==2 and model=='LG+C10' and fold>=0").test.sum()
    key['comparativeFits']=json.loads(pd.read_table(tables/'S33.tsv').to_json(orient='records',double_precision=15))
    key['estimator']={'pre':'E/2','post':'pooled at observed tips','R':'E/(2P)','forward':'R*L/(O-L-d)','inverse':'L+R*L/A','units':'Ma before present, durations in Myr'}
    key['sample']={'profile_draws':len(b),'observed':len(domains),'folds':3,'ages':'illustrative, not probabilities','specs':'S49','pilot':'S39'}
    key['panelSources']={f.stem:str(f) for f in Path('05_FIGURES/source_data').glob('*.tsv') if f.stem!='2Brefs'}
    key['observations']=json.loads(read('rates').to_json(orient='records',double_precision=15))
    key['milestones']=read('scenarios').to_dict('records')
    key['crucial']=json.loads(primary.to_json(orient='records',double_precision=15))
    key['panelSources']={v.stem:str(v) for v in Path('05_FIGURES/source_data').glob('*.tsv') if v.stem!='2Brefs'}
    key['uncertaintyDesign']={'profile':'S35 conditional two-length site fits, fixed likelihood nuisance parameters and within-copy shape','pairedControls':'S39, 20 independent EF free branch/profile IQ-TREE fits','conditional_draws':len(b),'source_tables':'S35–S40','assumedDates':'S29','selection':'S33'}
    key['projectTitle']='Ancient protein duplications challenge a Hadean origin of life'
    Path('09_HANDOVER/KEY_NUMBERS.json').write_text(json.dumps(key,allow_nan=False,ensure_ascii=False,separators=(',',':'),default=lambda v:None))
if __name__=='__main__':
    extend()
