import re,hashlib,gzip,json
import numpy as np,pandas as pd
from pathlib import Path
R=Path('software/LUCA-divtimes')
D=R/'00_data_formatting/01_inp_data'
H=R/'01_PAML/01_CODEML/out_CODEML/Hessian_part'
O=Path('results')
class Node:
 def __init__(self,t):
  self.k=[];x=next(t)
  if x=='(':
   while True:
    self.k.append(Node(t))
    if next(t)==')':break
   self.names=set.union(*(c.names for c in self.k))
  else:self.names={x.strip(chr(39))}
  self.b=float(next(t)[1:])
  self.id=hashlib.sha256(' '.join(sorted(self.names)).encode()).hexdigest()[:16]
 def walk(self):
  yield self
  for c in self.k:yield from c.walk()
def parse(s):
 return Node(iter(re.findall(r'[(),]|:[\d.eE+-]+|[^(),:;]+',re.sub(r'\s','',s).replace(';',':0'))))
def save(f,rows):pd.DataFrame(rows).to_csv(O/(f+'.tsv'),sep='\t',index=False)
old=pd.read_table(O/'relative_evolutionary_depth.tsv')
depth=[];tips=[];edges=[];summ=[];para=[];grid=[];thr=[];root=[]
for i,f in enumerate(old.family,1):
 if i<6:
  p=next(R.rglob(f'in_p{i}.BV'))
  assert p.read_bytes()==(H/str(i)/'rst2').read_bytes()
  a=next((D/'ind_aln').glob(f'*p{i}.phy'))
  assert a.name in (H/str(i)/'prepare_codeml/prepcodeml.ctl').read_text()
  seq={x.split()[0]:''.join(x.split()[1:]) for x in a.read_text().splitlines()[1:] if x.strip()}
  t=parse(p.read_text().strip().splitlines()[2]);B,=[c for c in t.k if all(n.endswith('_2') for n in c.names)]
  total=B.b;t.k.remove(B);t.names-=B.names;t.id=hashlib.sha256(' '.join(sorted(t.names)).encode()).hexdigest()[:16];A=t
  assert set(seq)==A.names|B.names
 else:
  t=parse(next(R.rglob('LUCAdup_topo_bl_rooted.tree')).read_text());A,B=sorted(t.k,key=lambda c:len(c.names));total=A.b+B.b
 assert [len(c.names) for c in (A,B)]==[121,125]
 rows=[]
 for j,c in enumerate([A,B],1):
  assert all(n.endswith('_'+str(j)) for n in c.names)
  arch,=[x for x in c.k if 'Methanocaldococcus_jannaschii_'+str(j) in x.names]
  eu=min((x for x in arch.walk() if {'Homo_sapiens_'+str(j),'Arabidopsis_thaliana_'+str(j)}<=x.names),key=lambda x:len(x.names))
  def visit(x,d,w):
   if x.k:
    for y in x.k:visit(y,d+y.b,w/len(x.k))
   else:
    n,=x.names
    dom='Eukarya' if n in eu.names else 'Archaea' if n in arch.names else 'Organelle' if re.search('chloro|mito',n) else 'Bacteria'
    occ=1 if i==6 else len(re.findall('[ACDEFGHIKLMNPQRSTVWY]',seq[n]))/len(seq[n])
    rows.append(dict(family=f,copy=j,tip=n,domain=dom,side='AE' if n in arch.names else 'B',distance=d,weight=w,occupancy=occ))
  visit(c,0,1)
  edges.append(dict(family=f,parent='duplication',child=c.id,copy=j,position=1,split='illustrative midpoint' if i<6 else 'FigTree',length=total/2 if i<6 else c.b,edge_total=total,taxa=','.join(sorted(c.names))))
 tips.extend(rows);a=pd.DataFrame(rows)
 for group,data in [('all',a),('observed',a[a.occupancy>0])][:2 if i<6 else 1]:
  for j,b in data.groupby('copy'):
   para.append(dict(family=f,subset=group,copy=j,post=b.distance.mean(),pre_midpoint=total/2,rho_midpoint_only=total/2/b.distance.mean(),identified=False))
   for dom,g in [('all',b),*b.groupby('domain')]:
    v=g.distance;q=np.quantile(v,[.025,.25,.5,.75,.975])
    summ.append(dict(family=f,subset=group,copy=j,domain=dom,n=len(v),missing=sum(g.occupancy==0),mean=v.mean(),sd=v.std(),min=v.min(),max=v.max(),iqr=q[3]-q[1],**dict(zip(['q025','q25','median','q75','q975'],q))))
 for frac in [0,.25,.5,.75,1]:
  x=frac*total;root.append(dict(family=f,fraction=frac,d1=x,d2=total-x,total=x+(total-x)))
 for subset,b in [('all',a),('observed',a[a.occupancy>0]),('half_sites',a[a.occupancy>=.5])][:3 if i<6 else 1]:
  for stat,v in dict(pooled=b.distance.mean(),median=b.distance.median(),copies=b.groupby('copy').distance.mean().mean(),sides=b.groupby(['copy','side']).distance.mean().mean(),domains=b[b.domain.isin(['Bacteria','Archaea'])].groupby(['copy','domain']).distance.mean().mean(),balanced=np.average(b.distance,weights=b.weight)).items():
   rho=total/2/v
   if subset=='all' and stat=='pooled':print(f,total,v,rho,old.rho[i-1])
   r=dict(family=f,subset=subset,n=len(b),stat=stat,total=total,pre=total/2,post=v,rho=rho)
   depth.append(r);thr.append(dict(**r,reference=4.54,threshold=4.54/(1+rho)))
   for age in [3,3.2,3.3,3.5,3.7,3.9,4,4.09,4.2,4.33,4.4]:grid.append(dict(**r,luca=age,duplication=age*(1+rho)))
save('validated_relative_evolutionary_depth',depth);save('ancestral_branch_decomposition',edges);save('paralogue_specific_distances',para);save('post_luca_distance_summaries',summ);save('conditional_duplication_chronologies',grid);save('conditional_luca_age_thresholds',thr)
save('conditional_chronology_uncertainty',[dict(family=f,status='point only, no validated joint covariance') for f in old.family])
pd.DataFrame(tips).to_csv(O/'checked_paths.tsv.gz',sep='\t',index=False)
for name,r in [('rooting',root),('taxon_sampling',depth)]:save('EF_'+name+'_sensitivity',[x for x in r if x['family']=='EF_Tu_G'])
if (O/'EF_bootstrap.tsv').exists():
 b=pd.read_table(O/'EF_bootstrap.tsv')
 u=[dict(family=f,status='point only') for f in old.family if f!='EF_Tu_G']
 for age in sorted(set(r['luca'] for r in grid)):
  v=age*(1+b.rho)
  u.append(dict(family='EF_Tu_G',status='observed fixed topology LG+F+G4 site bootstrap pilot',luca=age,n=len(v),q025=v.quantile(.025),median=v.median(),q975=v.quantile(.975)))
 save('conditional_chronology_uncertainty',u)
for i,f in enumerate(old.family[:5]):
 a=pd.DataFrame([r for r in tips if r['family']==f]);b=a[a['copy']==2]
 x=(a.distance.sum()+b.distance.sum()+len(b)*edges[2*i]['edge_total'])/371
 assert abs(x-old.d_post_mean[i])<1e-6
 assert a.tip.nunique()==246
