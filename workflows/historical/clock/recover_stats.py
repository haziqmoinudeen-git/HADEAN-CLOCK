from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import binomtest
from ef_iq import score,Phylo
import re
O=Path('results')
def save(f,r):pd.DataFrame(r).to_csv(O/(f+'.tsv'),sep='\t',index=False)
s=pd.read_table(O/'EF_simulation_branch_recovery_expanded.tsv')
b=pd.read_table(O/'EF_bootstrap_expanded.tsv')
for d,n in [(s,1200),(b,200)]:
 assert len(d)==n==d.seed.nunique() and not d.exit.any()
 assert np.allclose(d.rho,d['pre' if n==1200 else 'pre_total']/2/d.post)
s['pre_error']=s.pre-s.true_pre;s['post_error']=s.post-s.true_post;s['conditional42']=4.2*(1+s.rho)
s=s.merge(pd.read_table(O/'EF_simulation_design.tsv').drop(columns='reps'))
s['conditional_true_luca']=s.luca*(1+s.rho)
save('EF_magnitude_draws',s)
q=[];e=[]
for l,d in s.groupby('scenario'):
 assert len(d)==200
 for c in ['pre','post','rho','conditional42','pre_error','post_error']:
  v=d[c];q.append([l,c,len(v),*v.quantile([.025,.5,.95,.975,.99,1])])
 for c,t in [('rho',.4897),('rho',.7114),('rho',.936),('conditional42',6),('conditional42',7),('conditional42',8)]:
  k=int(sum(d[c]>t));z=binomtest(k,len(d)).proportion_ci()
  e.append([l,c,t,k,len(d),k/len(d),z.low,z.high,min(1,5*z.high),min(1,5*(1+k)/(1+len(d)))])
save('EF_magnitude_quantiles',pd.DataFrame(q,columns='scenario metric n q025 median q95 q975 q99 maximum'.split()))
save('EF_magnitude_exceedances',pd.DataFrame(e,columns='scenario metric threshold count n proportion lo95 hi95 five_exchangeable_union_upper five_exchangeable_adjusted_MC'.split()))
rng=np.random.default_rng(88271);idx=rng.integers(200,size=(10000,200));rows=[]
b['conditional42']=4.2*(1+b.rho)
for c in ['pre_total','post','rho','mean1','mean2','conditional42']:
 v=b[c].values;lo,hi=np.quantile(v[idx],[.025,.975],axis=1)
 rows.append([c,len(v),v.mean(),v.std(ddof=1),*np.quantile(v,[.025,.5,.975]),lo.std(),hi.std(),*np.quantile(lo,[.025,.975]),*np.quantile(hi,[.025,.975]),b.pre_total.cov(b.post)])
save('EF_bootstrap_summary2',pd.DataFrame(rows,columns='metric n mean sd p025 median p975 mcse_low mcse_high low_lower low_upper high_lower high_upper pre_post_cov'.split()))
a=pd.read_table(O/'EF_identity.tsv').set_index('tip')
w=Path('runs/research2');rows=[];splits=[]
for tag in ['free','free2','freeC20','sides','copies','LG','WAG','C10','C20','C40','C60']:
 d=Path('runs/EF_iq')/({'LG':'LG','WAG':'WAG','C20':'LG+C20'}[tag]+'+F+G4_full') if tag in ['LG','WAG','C20'] else w/tag
 if not (d/'fit.treefile').exists():continue
 t=Phylo.read(d/'fit.treefile','newick');txt=(d/'fit.iqtree').read_text()
 assert set(x.name for x in t.get_terminals())==set(a.index)
 sets={c:{x.name for x in c.get_terminals()} for c in t.find_clades()}
 match=[]
 for lab,target in [('copies',set(a[a['copy']==2].index))]+[(str(j)+side,set(g.index)) for (j,side),g in a.groupby(['copy','side'])]:
  c,v=min(sets.items(),key=lambda item:min(len(item[1]^target),197-len(item[1]^target)))
  diff=v^target
  if len(diff)>98:diff=set(a.index)-diff
  match.append(len(diff));splits.append([tag,lab,len(diff),c.confidence,c.branch_length,','.join(sorted(diff))])
 r=score(t) if not match[0] else [np.nan]*5
 rows.append([tag,float(re.search('Log-likelihood of the tree: ([-.0-9]+)',txt)[1]),float(re.search('Gamma shape alpha: ([.0-9]+)',txt)[1]),*r,*match])
save('EF_models2',pd.DataFrame(rows,columns='fit lnL alpha edge post rho copy1 copy2 copy_diff AE1_diff B1_diff AE2_diff B2_diff'.split()))
save('EF_topology_splits',pd.DataFrame(splits,columns='fit target discordant support length mismatches'.split()))
