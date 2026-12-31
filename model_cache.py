"""Export compact training parameters and fitted trees for fully independent scoring."""
from compare import *
def publish():
    entries=[]
    for i,k,f in itertools.product(parts,models,[-1,0,1,2]):
        key=f'{i}_{k}_{f}'
        filename=root/f'measured_{key}.json'
        item=json.loads(filename.read_text())
        src=getdir(i,k,f)/'fit.treefile'
        assert digest(src)==item['tree_hash']
        unique=Path('03_PHYLOGENETICS')/('profiles' if f<0 else 'folds')
        unique.mkdir(exist_ok=True)
        target=unique/(key+'.nwk')
        if f<0:
            existing={'LG':'2_LG','LG+C20':'2_LG+C20','LG+C10':'C10','LG+C40':'C40','LG+C60':'C60'}[models[k]] if i==2 else f'{i}_{models[k]}'
            file=Path('03_PHYLOGENETICS')/(existing+'.nwk')
            if file.exists():
                assert np.isclose(item['R'],measure(Phylo.read(file,'newick'))[0]/(2*measure(Phylo.read(file,'newick'))[3]))
                target=file
        if not target.exists():
            target.write_bytes(src.read_bytes())
        item['tree']=str(target)
        item['stored_hash']=digest(target)
        entries.append(item)
    # Predictive site vectors are sufficient for a model comparison under pre-specified folds.
    save(pd.DataFrame(entries),data/'profile_panel.tsv')
if __name__=='__main__':
    publish()
