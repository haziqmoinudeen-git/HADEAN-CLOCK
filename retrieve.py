"""Fetch upstream inputs in an ignored directory and audit every retained path."""
from analysis import *
from io import StringIO
import urllib.request, os
base=Path(os.getenv('LUCA_INPUT','external'))
paths=pd.read_table(data/'checked_paths.tsv.gz')
labels=read("sequence_manifest")
for item in read('data_sources').itertuples():
    f=base/item.source.split('a2bf515fe3dddfc006b6d19e5444259857c62557/')[1]
    if not f.exists():
        f.parent.mkdir(parents=True,exist_ok=True)
        f.write_bytes(urllib.request.urlopen(item.source,timeout=40).read())
    assert hashlib.sha256(f.read_bytes()).hexdigest()==item.sha256
    if f.suffix=='.phy':
        sequences={l.split()[0]:l.split()[1] for l in f.read_text().splitlines()[1:] if l.strip() and l.split()[1].strip('-')}
        if '_EF_' in f.name:
            Path('external').mkdir(exist_ok=True)
            Path('external/EF.fa').write_text(''.join('>'+n+'\n'+seq+'\n' for n,seq in sequences.items()))
        continue
    tree=Phylo.read(StringIO(f.read_text().split(';')[0].strip()[3:].strip().replace(': ',':')+';'),'newick')
    row=read('pre_luca_branch_lengths').iloc[int(f.stem[-1])-1]
    g=paths[(paths.family==row.family)&(paths.occupancy>0)]
    keep={v.name for v in tree.get_terminals()}
    assert len(keep)==246
    allpaths=paths[paths.family==row.family].set_index("tip").distance.to_dict()
    edge,a,b,post=measure(tree,set(g.tip),allpaths)
    assert np.isclose(edge,row.d_pre_total_subs_per_site)
    assert np.isclose(post,g.distance.mean())
    print(row.family,"verified")
# Standard IQ-TREE profile file supplied by the analyst.
for name,digest in [('lg.dat','bf05bee9a1917601feb688e6729a63205289b4324486ae2194333f181811cf44'),('profiles','212b9fb88c3220ff12f63d9d84bfefa296ef01e87004b49abf18fd8afb90cf8d')]:
    file=Path('external')/name
    if name=='lg.dat' and not file.exists():
        file.write_bytes(urllib.request.urlopen('https://raw.githubusercontent.com/abacus-gene/paml/master/dat/lg.dat',timeout=30).read())
    if file.exists():
        assert hashlib.sha256(file.read_bytes()).hexdigest()==digest
profile_path=Path('external/profiles')
if not profile_path.exists():
    raw=urllib.request.urlopen('https://raw.githubusercontent.com/iqtree/iqtree2/v2.3.6/model/modelmixture.cpp',timeout=35).read().decode()
    profile_path.write_text(''.join(l+'\n' for l in raw.splitlines() if l.startswith(('frequency C10pi','frequency C20pi','frequency C40pi','frequency C60pi'))))
    assert hashlib.sha256(profile_path.read_bytes()).hexdigest()==digest
