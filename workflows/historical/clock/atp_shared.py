from Bio import SeqIO,Align
from pathlib import Path
from collections import defaultdict,Counter
import pandas as pd
d=Path('data/atp2');q={x.id:str(x.seq) for x in SeqIO.parse(next(d.glob('*_cd99.faa')),'fasta')}
a={x.split()[0]:x.split()[1].replace('-','') for x in next(Path('software/LUCA-divtimes').glob('00*/01*/ind*/*ATP*')).read_text().splitlines()[1:] if x.strip()}
def kmers(s):return {s[j:j+10] for j in range(len(s)-9)}
index=defaultdict(list)
for k,v in q.items():
 for z in kmers(v):index[z].append(k)
align=Align.PairwiseAligner(mode='local',match_score=2,mismatch_score=-1,open_gap_score=-4,extend_gap_score=-.2)
rows=[]
for n,v in a.items():
 if not v:continue
 candidates=Counter(k for z in sorted(kmers(v)) for k in index[z])
 best=('',0,0,0,False)
 for k,c in candidates.most_common(3):
  x,y=align.align(v,q[k])[0].indices;m=(x>=0)&(y>=0)
  identical=sum(v[i]==q[k][j] for i,j in zip(x[m],y[m]))
  if identical>best[2]:best=(k,c,identical,int(m.sum()),v in q[k])
 k,c,h,t,sub=best;rows.append([n,len(v),k,c,h,t,h/max(1,t),t/len(v),sub])
x=pd.DataFrame(rows,columns='Moody n Mahendrarajah kmers identical aligned identity coverage exact_substring'.split())
x.to_csv('results/ATP_shared.tsv',sep='\t',index=False)
print(len(x),x.exact_substring.sum(),((x.identity>=.99)&(x.coverage>=.9)).sum(),((x.identity>=.99)&(x.coverage>=.9)&(x.identity==1)).sum())
