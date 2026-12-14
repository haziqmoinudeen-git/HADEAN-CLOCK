"""External transfer screen. No ancient node lengths enter these predictors."""
from pathlib import Path
import itertools,numpy as np,pandas as pd
from scipy.special import gammainc,gammaincinv
import ef_iq as ef
O=Path('results')
seq={**ef.seq,**pd.read_table(O/'EF_descendant_projection.tsv').set_index('accession').projected.to_dict()}
from desc_map import map_pair,frag,glob,t
raw=ef.seq['Homo_sapiens_1'];idx=[i for i,c in enumerate(raw) if c!='-']
anchor=t.at['P68104','Sequence'];frog=t.at['P13549','Sequence']
z=map_pair(frag,raw.replace('-',''),anchor);h=map_pair(glob,anchor,frog)
projected=['-']*232
for i,j in z.items():
 if j in h:projected[idx[i]]=frog[h[j]]
seq['P13549']=''.join(projected)
tax=['animal' ,'plant','fungus']
# Two copies in each row, with no shared calibration split across folds.
events=[
('Boreoeutheria',0,.0616,.1646,['P68104 P10126 P62630 P68105','P13639 P58252 P05197 P55823'],['P68103','Q3SYU2']),
('Amniota',0,.318,.3329,['Q90835','Q90705'],['P68104 P10126 P68103 P62630 P68105','P13639 P58252 Q3SYU2 P05197 P55823']),
('Tetrapoda',0,.337,.351,['P13549','Q7ZXP8'],['P68104 Q90835','P13639 Q90705']),
('Metazoa',0,.574,.609,['Amphimedon_queenslandica_1','Amphimedon_queenslandica_2'],['P68104 Limulus_polyphemus_1 Hydra_vulgaris_1','P13639 Limulus_polyphemus_2 Hydra_vulgaris_2']),
('Embryophyta',1,.43054,.5155,['Physcomitrella_patens_1','Physcomitrella_patens_2'],['P0DH99 O64937','Q9ASR1 Oryza_sativa_2']),
('monocot_eudicot',1,.125,.2472,['O64937 Q41803 Q03033','Oryza_sativa_2'],['P0DH99 P17786 P25698','Q9ASR1']),
('Fungi',2,.3921,1.891,['Batrachochytrium_dendrobatidis_1','Batrachochytrium_dendrobatidis_2'],['Agaricus_bisporus_1 P02994 P0CT53 Q01372 P0CY35','Agaricus_bisporus_2 P32324 O14460 Q96X45 Q5A0M4'])]
# LG equilibrium and alpha 1, no estimated ancient weights
lg=np.array(Path('software/paml/dat/lg.dat').read_text().split()[:210],float)
p=lg[190:];p/=p.sum();q=np.zeros((20,20));q[np.tril_indices(20,-1)]=lg[:190]
q=(q+q.T)*p;q-=np.diag(q.sum(1));q/=-p@q.diagonal()
l,u=np.linalg.eigh(np.sqrt(p[:,None]/p[None,:])*q)
g=np.geomspace(1e-7,12,1400)
r=4*np.diff(gammainc(2,gammaincinv(1,np.linspace(0,1,5))))
m=u*np.sqrt(p[:,None]);logj=np.log(((m*np.exp(g[:,None,None]*l*r[:,None]).mean(1)[:,None,:])@m.T).reshape(len(g),400))
rng=np.random.default_rng(613014);W=np.vstack((np.ones(232),rng.multinomial(232,np.ones(232)/232,500)))
aa='ARNDCQEGHILKMFPSTWYV'
def fit(i,j):
 c=np.zeros((232,400))
 for k,(a,b) in enumerate(zip(seq[i],seq[j])):
  if a in aa and b in aa:c[k,20*aa.index(a)+aa.index(b)]=1
 assert c.sum()>180
 v=c.sum(0)>0
 return g[((W@c[:,v])@logj[:,v].T).argmax(1)]/2
D=[];T=[];records=[]
for name,cl,lo,hi,left,right in events:
 age=np.r_[np.sqrt(lo*hi),np.exp(rng.uniform(np.log(lo),np.log(hi),500))]
 for j in range(2):
  d=np.mean([fit(x,y) for x,y in itertools.product(left[j].split(),right[j].split())],0)
  records.append([name,tax[cl],j+1,left[j],right[j],lo,hi,d[0],d[0]/hi,d[0]/lo,*np.quantile(d[1:]/age[1:],[.025,.975]),sum(d[1:]<=5.01e-8)])
  D.append(d);T.append(age)
a=pd.DataFrame(records,columns='event clade copy left right min max distance rate_min rate_max q025 q975 floor_draws'.split())
a.to_csv(O/'EF_expanded_rates.tsv',sep='\t',index=False)
D=np.array(D);T=np.array(T);y=np.log(D/T);out=[]
for i,h in a.iterrows():
 if h.distance<=5.01e-8:continue
 tr=(a.clade!=h.clade)&(a.distance>5.01e-8)
 # equal total weight per training clade, both copies held out together
 wt=np.array([1/(tr&(a.clade==x)).sum() if x!=h.clade else 0 for x in a.clade])
 def avg(mask):return np.average(y[mask],axis=0,weights=wt[mask])
 common=avg(tr);same=avg(tr&(a['copy']==h['copy']))
 for label,rate in [('pooled',common),('copy',same),('half_shrink',.5*(same+common)),('single',y[a.index[(a.event==('Embryophyta' if h.clade=='animal' else 'Metazoa'))&(a['copy']==h['copy'])][0]])]:
  v=D[i]/np.exp(rate)
  out.append([h.event,h.clade,h['copy'],label,h['min'],h['max'],v[0],*np.quantile(v[1:],[.025,.975]),h['min']<=v[0]<=h['max'],np.mean((v[1:]>=h['min'])&(v[1:]<=h['max'])),max(0,np.log(h['min']/v[0]),np.log(v[0]/h['max']))])
z=pd.DataFrame(out,columns='event holdout copy model min max predicted q025 q975 in_window overlap_fraction abs_log_miss'.split())
z.to_csv(O/'EF_rate_holdout2.tsv',sep='\t',index=False)
print(z.groupby('model').agg({'in_window':'sum','abs_log_miss':'mean'}))
print(z.groupby(['model','holdout']).abs_log_miss.mean().unstack())
