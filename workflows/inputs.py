"""Acquire individual pinned inputs or audit an existing read-only source tree."""
import argparse,csv,hashlib,io,math,re,shutil,statistics,subprocess
from pathlib import Path
from hadean_clock import read,closure
p=argparse.ArgumentParser()
p.add_argument('root',type=Path)
p.add_argument('--fetch',action='store_true',help='Fetch only the seven inputs for this independent check')
a=p.parse_args()
manifest=list(csv.DictReader(open('data/manifests/inputs.tsv'),delimiter='\t'))
def get(suffix):
    row,=[r for r in manifest if r['path'].endswith(suffix)]
    f=a.root/row['path']
    if not f.is_file() and a.fetch:
        f.parent.mkdir(exist_ok=True,parents=True)
        size=int(row['bytes'])
        if size>20_000_000 or shutil.disk_usage(f.parent).free-size<10_000_000_000:
            raise ValueError('Insufficient space or unexpected size')
        b=subprocess.check_output(['curl','--proto','=https','--max-filesize',str(size),'--retry','2','--connect-timeout','10','--max-time','60','-fsSL',row['source']])
        if hashlib.sha256(b).hexdigest()!=row['sha256']:raise ValueError('Upstream revision mismatch')
        with f.open('xb') as h:h.write(b)
    with f.open('rb') as h:
        if hashlib.file_digest(h,'sha256').hexdigest()!=row['sha256']:raise ValueError(f)
    return f

from Bio import Phylo
raw=get('LUCAdup_246sp_allcb_calib_MCMCtree.tree').read_text().splitlines()[1]
pattern=r"\[.*?\]|#\d+|'[^']+'"
marks=re.findall(pattern,raw);idx=iter(range(len(marks)))
t=Phylo.read(io.StringIO(re.sub(pattern,lambda m:'x'+str(next(idx)),raw)),'newick')
drivers={};classes={};rows=[];parents={}
for i,c in enumerate(t.get_nonterminals(),246):
    token=marks[int(c.name[1:])] if c.name else ''
    k=drivers.setdefault(re.search(r'#\d+',token)[0],i) if '#' in token else i
    classes[c]=k
    for child in c:parents[child]=k
    rows.append(dict(class0=k,parents0=str(parents.get(c,'')),published_cal='B{' in token))
assert [x['class0'] for x in rows]==[int(x['class0']) for x in read('temporal_dimension_inventory')]
assert closure(rows)[2:]==(46,77) and closure(rows,True)[3]==0
print('Raw tree and all merged classes agree')
with get('in_5parts.BV').open() as f:
    trees=[line for line in f if line.lstrip().startswith('(')]
assert len(trees)==5
for i,(s,row) in enumerate(zip(trees,read('validated_relative_evolutionary_depth')),1):
    records=[v.split() for v in get(f'p{i}.phy').read_text().splitlines()[1:] if v.strip()]
    names={x[0] for x in records if re.search('[ACDEFGHIKLMNPQRSTVWY]',''.join(x[1:]))}
    tree=Phylo.read(io.StringIO(s),'newick')
    split,=[c for c in tree.root if all(t.name.endswith('_2') for t in c.get_terminals())]
    tree.root.clades.remove(split)
    paths={t.name:c.distance(t) for c in [tree.root,split] for t in c.get_terminals() if t.name in names}
    H=statistics.mean(paths.values());rho=split.branch_length/(2*H)
    assert len(paths)==len(names)==int(row['n']) and abs(rho-float(row['rho']))<1e-10
    print(row['family'],len(paths),rho)
