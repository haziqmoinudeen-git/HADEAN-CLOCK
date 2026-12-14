from Bio import Phylo
from pathlib import Path
from io import StringIO
import numpy as np,pandas as pd
from collections import Counter
D=Path('data/atp2')
txt=next(D.glob('*iqtree')).read_text()
trees=[x for x in txt.splitlines() if x.startswith('(')]
assert len(trees)==2 and trees[1]==next(D.glob('*contree')).read_text().strip()
rows=[]
for name,s in zip(['ML','consensus','fixed_LG_F_G4'],trees+[Path('runs/research2/ATP_safe/fit.treefile').read_text()]):
 t=Phylo.read(StringIO(s),'newick')
 labels=lambda c:Counter('_'.join(x.name.split('|')[0].split('_')[:2]) for x in c.get_terminals())
 cat={'V1_alpha','F1_beta'}
 c,=[x for x in t.get_nonterminals() if sum(labels(x).values())==759 and set(labels(x))==cat]
 a=next(x for x in t.get_nonterminals() if c in x.clades)
 length=c.branch_length;support=c.name or c.confidence
 t.root_with_outgroup(c,outgroup_branch_length=length/2)
 paths=[];types=[]
 for y in t.root:
  z=labels(y);print(name,z,[labels(q) for q in y])
  for x in y.get_terminals():paths.append(y.distance(x));types.append('_'.join(x.name.split('|')[0].split('_')[:2]))
 post=np.mean(paths);rho=length/2/post
 assert len(paths)==1520 and abs(sum(y.branch_length for y in t.root)-length)<1e-7
 rows.append(dict(tree=name,n=len(paths),edge=length,support=support,post=post,rho=rho,conditional42=4.2*(1+rho),**{k:np.mean(np.array(paths)[np.array(types)==k]) for k in set(types)}))
pd.DataFrame(rows).to_csv('results/ATP_independent.tsv',sep='\t',index=False)
