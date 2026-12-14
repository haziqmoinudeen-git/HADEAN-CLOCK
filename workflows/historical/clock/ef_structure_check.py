from collections import Counter
from Bio import SeqIO
from pathlib import Path
import pandas as pd,numpy as np,re
import ef_iq as ef
orig=ef.seq
realign={x.id:str(x.seq).upper() for x in SeqIO.parse('runs/EF_structure/mafft/aligned','fasta')}
m=pd.read_table('results/EF_structure_map.tsv')
aligned=np.full((197,232),-1)
long=[]
for i,(k,v) in enumerate(orig.items()):
 assert v.replace('-','')==realign[k].replace('-','')
 aligned[i,np.where(np.array(list(v))!='-')[0]]=np.where(np.array(list(realign[k]))!='-')[0]
 for gap in re.finditer('-{10,}',v):long.append(dict(tip=k,first=gap.start()+1,last=gap.end(),length=gap.end()-gap.start(),terminal=gap.start()==0 or gap.end()==232))
pd.DataFrame(long).to_csv('results/EF_structure_gaps.tsv',sep='\t',index=False)
for i,col in enumerate(aligned.T):
 data=col[col!=-1];pos,n=Counter(data).most_common(1)[0]
 m.loc[i,'mafft_pos']=pos+1;m.loc[i,'agreement']=n/len(data)
 for j in [1,2]:
  v=col[[k.endswith('_'+str(j)) for k in orig]]
  m.loc[i,'agree'+str(j)]=(v==pos).sum()/(v!=-1).sum() if (v!=-1).any() else np.nan
m['agreement90']=m[['agree1','agree2']].min(axis=1,skipna=False)>=.9
m[['site','tu_pos','g_pos','mafft_pos','agreement','agree1','agree2','agreement90','C_core']].to_csv('results/EF_structure_agreement.tsv',sep='\t',index=False)
for k in ['C_core','D_confident','through_II','C_terminal','B_GTPase','II_only']:
 d=m[m[k]];print(k,len(d),d.agreement90.sum(),d.agreement.mean())
print('long gap instances',len(long),len(set(v['tip'] for v in long)),max(x['length'] for x in long))
print('MAFFT length',len(next(iter(realign.values()))))
