from Bio import Align,SeqIO
import pandas as pd
from pathlib import Path
a=Align.PairwiseAligner(mode='local',substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
refs=[str(SeqIO.read('data/'+x+'.fa','fasta').seq) for x in ['P0CE47','P0A6M8']]
paths=pd.read_table('results/checked_paths.tsv.gz')
d=paths[(paths.family=='EF_Tu_G')&(paths.occupancy>0)].copy()
s={x.split()[0]:x.split()[1].replace('-','') for x in next(Path('software/LUCA-divtimes').glob('00*/01*/ind*/*EF*')).read_text().splitlines()[1:] if x.strip()}
for r,n in zip(refs,['Tu','G']):d[n]=[a.score(r,s[t]) for t in d.tip]
d['preferred']=1+(d.G>d.Tu).astype(int)
d.to_csv('results/EF_identity.tsv',sep='\t',index=False)
print(d.groupby(['copy','domain','preferred']).size());print(d[d.preferred!=d['copy']].tip.tolist()[:15]);print(d[d.tip=='Oryza_sativa_1'])
