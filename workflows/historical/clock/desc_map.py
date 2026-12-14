"""Project reviewed full eukaryotic homologues onto Moody EF columns for rate comparison."""
from pathlib import Path
import pandas as pd, numpy as np
from Bio import Align
import ef_iq as ef
from Bio.Align import substitution_matrices
D=Path('data/descendant')
t=pd.concat(pd.read_table(f) for f in D.glob('*.tsv')).drop_duplicates().set_index('Entry')
mat=substitution_matrices.load('BLOSUM62')
local=Align.PairwiseAligner(mode='local',substitution_matrix=mat,open_gap_score=-4,extend_gap_score=-.3)
frag=Align.PairwiseAligner(mode='local',substitution_matrix=mat,open_gap_score=-1,extend_gap_score=-.05)
glob=Align.PairwiseAligner(mode='global',substitution_matrix=mat,open_gap_score=-11,extend_gap_score=-1)
ref={'animal1':('Homo_sapiens_1','P68104'),'animal2':('Homo_sapiens_2','P13639'),'plant1':('Arabidopsis_thaliana_1','P0DH99'),'plant2':('Arabidopsis_thaliana_2','Q9ASR1'),'fungus1':('Saccharomyces_cerevisiae_1','P02994'),'fungus2':('Homo_sapiens_2','P13639')}
use={'animal1':'P68104 P10126 P68103 P62630 P68105 Q90835 P13549 P17506 Q92005 P08736 P05303 P19039 P53013','animal2':'P13639 P58252 P05197 P13060 Q3SYU2 Q90705 Q7ZXP8 P29691 P55823','plant1':'O64937 P0DH99 Q8GTY0 Q8W4H7 Q0WL56 Q41803 Q03033 P17786 P25698','plant2':'Q9ASR1 Q7XTK1','fungus1':'P02994 P0CT53 Q01372 P0CY35','fungus2':'P32324 O14460 Q96X45 Q5A0M4'}
def map_pair(aligner,a,b):
 z=aligner.align(a,b)[0];i,j=z.indices;valid=(i>=0)&(j>=0)
 return dict(zip(i[valid],j[valid]))
def project():
 m=[];q={}
 for label,(n,acc) in ref.items():
  raw=ef.seq[n];idx=[i for i,c in enumerate(raw) if c!='-'];a=raw.replace('-','');b=t.at[acc,'Sequence']
  loc=map_pair(frag,a,b)
  for z in use[label].split():
   c=t.at[z,'Sequence'];f=map_pair(glob,b,c)
   out=['-']*232
   for i,j in loc.items():
    if j in f:out[idx[i]]=c[f[j]]
   q[z]=''.join(out)
   m.append([label,n,acc,z,t.at[z,'Entry Name'],t.at[z,'Reviewed'],len(c),len(a),len(loc),sum(a[i]==b[j] for i,j in loc.items()),232-q[z].count('-'),sum(x==y!='-' for x,y in zip(raw,q[z])),q[z]])
 pd.DataFrame(m,columns='group anchor anchor_acc accession id status full_len n_anchor n_mapped n_anchor_exact coverage matches_anchor projected'.split()).to_csv('results/EF_descendant_projection.tsv',sep='\t',index=False)
 return q
def diagnose():
 a=ef.seq['Oryza_sativa_1'].replace('-','')
 m=[]
 for z,b in t.Sequence.items():
  if t.at[z,'Organism (ID)'] not in [39946,39947,3702,4530]:continue
  f=map_pair(frag,a,b)
  m.append([z,t.at[z,'Entry Name'],t.at[z,'Protein names'],local.score(a,b),len(f),sum(a[i]==b[j] for i,j in f.items())])
 pd.DataFrame(m,columns='accession id annotation BLOSUM62 aligned_relaxed identical_relaxed'.split()).sort_values('BLOSUM62',ascending=False).to_csv('results/EF_rice_screen.tsv',sep='\t',index=False)
if __name__=='__main__':
 import tempfile,subprocess,re,sys
 q=project();diagnose()
 rows=[]
 for name in ['without_rice_1','canonical_rice_1']:
  a=ef.seq.copy()
  if name=='without_rice_1':del a['Oryza_sativa_1']
  else:a['Oryza_sativa_1']=q['O64937']
  with tempfile.TemporaryDirectory(dir=None) as d:
   w=Path(d);(w/'seq').write_text(''.join('>'+k+'\n'+v+'\n' for k,v in a.items()))
   ef.Phylo.write(ef.prep(a),w/'topo','newick',plain=True)
   with (w/'stdout').open('w') as out:
    subprocess.run(['/usr/bin/time','-o','time','-f','%e %U %S %M %x',sys.argv[1],'-s','seq','-te','topo','-m','LG+F+G4','-seed','127731','-keep-ident','-pre','fit'],cwd=w,stdout=out,stderr=out,check=True)
   rows.append([name,len(a),*ef.score(ef.Phylo.read(w/'fit.treefile','newick')),127731,*(w/'time').read_text().split(),sum(f.stat().st_size for f in w.iterdir())])
 pd.DataFrame(rows,columns='scenario n pre post rho post1 post2 seed wall_s user_s system_s peak_KiB exit work_bytes'.split()).to_csv('results/EF_rice_refits.tsv',sep='\t',index=False)
