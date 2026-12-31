from pathlib import Path
import json, hashlib, itertools
import numpy as np
import pandas as pd
from Bio import Phylo
data=Path('01_DATA')
tables=Path('06_SUPPLEMENTARY/tables')
def read(f):
    return pd.read_table(data/(f+'.tsv'))
def save(df,name):
    df.to_csv(name,sep='\t',index=False)
def ratio(edge,left,right):
    return edge/(left+right)
def scale(origin,luca,delay):
    window=origin-luca-delay
    return luca/window if window>0 else None
def measure(t,keep=None,expected=None):
    graph={v:{} for v in t.find_clades()}
    for v in graph:
        for child in v:
            graph[v][child]=graph[child][v]=child.branch_length
    def walk(v,parent,d):
        if v.is_terminal():
            yield v.name,d
        for w,length in graph[v].items():
            if w!=parent:
                yield from walk(w,v,d+length)
    tips=t.get_terminals()
    groups=[{v.name for v in tips if v.name.endswith('_'+i)} for i in '12']
    assert sum(map(len,groups))==len(tips)==len(set(v.name for v in tips))
    hits=[]
    for v in graph:
        for w,length in graph[v].items():
            if set(dict(walk(v,w,0)))==groups[0]:
                hits.append((length,dict(walk(v,w,0)),dict(walk(w,v,0))))
    edge,a,b=hits[0]
    assert len(hits)==1 and set(b)==groups[1]
    if expected is not None:
        assert set(expected)==set(a)|set(b)
        assert all(abs(expected[n]-d)<1e-5 for n,d in (a|b).items())
    if keep is None:
        keep=set(a)|set(b)
    assert keep<=set(a)|set(b)
    return (edge,*(np.mean([d for n,d in x.items() if n in keep]) for x in [a,b]),
            np.mean([d for n,d in (a|b).items() if n in keep]))
def archived():
    paths=pd.read_table(data/'checked_paths.tsv.gz')
    rows=[]
    def add(family,model,n,edge,a,b,pooled,source):
        rows.append([family,model,n,edge,a,b,pooled,edge/(2*pooled),ratio(edge,a,b),edge/(2*a),edge/(2*b),source])
    for row in read('pre_luca_branch_lengths').iloc[:5].itertuples():
        g=paths[(paths.family==row.family)&(paths.occupancy>0)]
        a,b=g.groupby('copy').distance.mean()
        add(row.family,'LG archive',len(g),row.d_pre_total_subs_per_site,a,b,g.distance.mean(),'checked_paths + pre_luca_branch_lengths')
        observed=read('validated_relative_evolutionary_depth')
        original=observed.query("family==@row.family and subset=='observed' and stat=='pooled'")
        assert np.isclose(rows[-1][7], original.rho.item())
    for m in ['LG','C20','C40','C60','free','freeC20','C10']:
        file='03_PHYLOGENETICS/'+m+'.nwk'
        tree=Phylo.read(file,'newick')
        edge,a,b,post=measure(tree)
        print(m,edge,a,b,edge/(2*post))
        assert np.isclose(edge/(2*post),read("EF_models2").set_index("fit").loc[m,"rho"])
        add('EF_Tu_G',m,len(tree.get_terminals()),edge,a,b,post,file)
    for fit in read("refits").itertuples():
        fam=rows[fit.part-1][0]
        tree=Phylo.read(fit.tree,"newick")
        assert len(tree.get_terminals())==fit.tips
        e,u,v,p=measure(tree)
        assert np.allclose([e,u,v,p,e/(2*p)],[fit.edge,fit.mean1,fit.mean2,fit.pooled,fit.R])
        if fit.part==2:
            assert np.isclose(e/(2*p),next(z[7] for z in rows if z[1]==fit.arm.replace("LG+","")))
        else:
            add(fam,fit.arm,fit.tips,e,u,v,p,fit.tree)
    for fit in read("EF_structure_fits").itertuples():
        if fit.subset=="A_original":
            continue
        tree=Phylo.read(f"03_PHYLOGENETICS/{fit.subset}.nwk","newick")
        e,u,v,p=measure(tree)
        assert np.isclose(e/(2*p),fit.rho)
    master=pd.DataFrame(rows,columns='family model tips edge post1 post2 pooled R equalCopy midpoint1 midpoint2 source'.split())
    boot=read('EF_bootstrap_expanded')
    assert len(boot)==boot.seed.nunique()==200
    r=boot.pre_total/(2*boot.post)
    assert np.allclose(r,boot.rho)
    lo,hi=r.quantile([.025,.975])
    distributions={("EF_Tu_G","LG"):r}
    rb=read('refit_boot')
    for part,group in rb.groupby("part"):
        assert len(group)==group.seed.nunique()==100
        assert np.allclose(group.edge/(2*group.pooled),group.R)
        distributions[(rows[part-1][0],"LG")]=group.R
    master["lower"]=[distributions[(f,m)].quantile(.025) if (f,m) in distributions else None for f,m in zip(master.family,master.model)]
    master["upper"]=[distributions[(f,m)].quantile(.975) if (f,m) in distributions else None for f,m in zip(master.family,master.model)]
    grid=[]
    inv=[]
    save(master,'04_RESULTS/MASTER_DIVERGENCE_RESULTS.tsv')
    for row in master.itertuples():
        if row.model=='LG':
            lo_r,hi_r=row.lower,row.upper
        for t in range(3500,4301,50):
            for o,d in itertools.product(sorted(set(range(4000,4561,40))|{4330,4360,4450,4400,4200}),[0,25,50,100,200]):
                k=scale(o,t,d)
                grid.append([row.family,row.model,o,t,d,o-t-d,'open' if k else 'incompatible',k*row.R if k else None,k*lo_r if k and row.model=='LG' else None,k*hi_r if k and row.model=='LG' else None])
            for rate in [1,2,5,10,20,50,100]:
                duration=row.R*t/rate
                inv.append([row.family,row.model,t,rate,duration,t+duration,lo_r*t/rate if row.model=='LG' else None,hi_r*t/rate if row.model=='LG' else None])
    g=pd.DataFrame(grid,columns='family model originMa lucaMa delayMyr windowMyr status fold low high'.split())
    i=pd.DataFrame(inv,columns='family model lucaMa assumedFold requiredMyr duplicationMa lowMyr highMyr'.split())
    cv=read('EF_final_cv')
    old=read('EF_profile_CV')
    scores={m:old[old.fit.str.startswith(m+'fold')].test_lnL.sum() for m in ['LG','C20']}
    scores.update({'C'+str(c):x for c,x in cv.groupby('C').test.sum().items()})
    assert np.isclose(scores['C60']-scores['C20'],cv[cv.C==60].gain_over_C20.sum())
    assert np.allclose(read('EF_final_cv').train,read('EF_final_cv').recomputed,rtol=0,atol=.01)
    secondary=read("family_cv")
    assert len(secondary)==24 and (secondary.training-secondary.recomputed).abs().max()<.02
    key=dict(divergence=json.loads(master.to_json(orient='records',double_precision=15)),LG95=[lo,hi],heldout=scores,grid=json.loads(g.to_json(orient='records',double_precision=15)),inverse=json.loads(i.to_json(orient='records',double_precision=15)),sources=read('data_sources').to_dict('records'),benchmarks=read('rates').fillna('').to_dict('records'))
    Path('09_HANDOVER/KEY_NUMBERS.json').write_text(json.dumps(key,allow_nan=False))
    for index,frame in enumerate([read('candidates'),read('sequence_manifest'),read('EF_structure_map'),read('EF_structure_fits'),master,read('EF_models2'),old,cv,boot,read('EF_topology_splits'),read('EF_iq'),read('validated_relative_evolutionary_depth'),g,i,read('rates'),read('ATP_independent'),read('EF_substitution_model_sensitivity'),paths,read('pre_luca_branch_lengths'),read('data_sources'),read('refits'),rb,read('family_cv'),read('accessions'),read('EF_decoy_sensitivity'),read('EF_additional'),read('EF_profile_sites'),read('EF_structure_agreement'),read('scenarios')],1):
        save(frame,tables/f'S{index:02}.tsv')
    save(g,'04_RESULTS/ACCELERATION.tsv')
    save(i,'04_RESULTS/INVERSE.tsv')

    # Historical chronology is replaced by the complete grid.
    # print(g.query("model=='C60' and originMa==4330 and delayMyr==0 and lucaMa%100==0").fold.round(2).tolist())

def build():
    archived()
    from comparison_tables import collect_panel
    from atlas import project
    from panel_outputs import extend
    collect_panel()
    project()
    extend()
if __name__=='__main__':
    build()
