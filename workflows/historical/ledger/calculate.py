from pathlib import Path
import pandas as pd,numpy as np,json,math,networkx as nx
R=Path('docs/data')
def read(p):return pd.read_table(p,float_precision='round_trip')
def tab(n):return read(R/(n+'.tsv'))
def write(data,name):pd.DataFrame(data).to_csv('build/'+name+'.tsv',sep='\t',index=False)
# Check graph independently from the saved equivalence classes and parent sets
g=nx.DiGraph();cal=set()
for r in tab('temporal_dimension_inventory').fillna('').itertuples():
 g.add_node(r.class0)
 for j in str(r.parents0).split(','):
  if j:g.add_edge(int(j),r.class0)
 if r.published_cal and r.class0 not in (246,247):cal.add(r.class0)
y=set.union(*[nx.descendants(g,i)|{i} for i in cal])
assert (len(g),g.size(),len(y),len(cal),len(nx.descendants(g,247)))==(124,135,46,12,122)
assert nx.is_directed_acyclic_graph(g)
M={r.fit:(r.edge,r.post,r.rho) for r in tab('EF_models2').itertuples()}
for r in tab('EF_structure_fits').itertuples():
 if r.subset in ('C_core','C_core_C20','B_GTPase','D_confident'):M[r.subset]=(r.pre_total,r.post,r.rho)
v=tab('validated_relative_evolutionary_depth').query("family=='EF_Tu_G'").iloc[0]
M['deposited']=(v.total,v.post,v.rho)
a=tab('EF_decoy_sensitivity').iloc[0];M['decoy_removed']=(a.edge,a.post,a.rho)
for i,r in tab('EF_substitution_model_sensitivity').query("filter=='observed_paths'").iterrows():M['CODEML_'+r.model]=(r.pre_total,r.post,r.rho)
refs=tab('matched_summary').set_index('model')
B={'CAI':4.5673,'Earth':4.54,'habitability':4.40,'RNA':4.33}
X=[1,2,5,10,15,20,30,40,50,100]
T=4.2
A=[];C=[];U=[]
for k in ['LG','C10','C20','C40','C60','C_core','C_core_C20','WAG',*[x for x in M if x not in refs.index]]:
 D,H,r=M[k]
 assert np.isclose(D/2/H,r,rtol=1e-12)
 b={'fit':k,'D':D,'mean_pre':D/2,'mean_post':H,'rho':r,'LUCA_Ga':T,'post_rate':H/T}
 for x in X:b['age_Ga_x'+str(x)]=T*(1+r/x)
 for tag,t in B.items():
  q=D/(2*(t-T));b['required_rate_'+tag]=q
  c=dict(fit=k,benchmark=tag,benchmark_Ga=t,available_Gyr=t-T,required_rate=q,post_rate=H/T,fold_post=q*T/H)
  assert math.isclose(T*(1+r/c['fold_post']),t)
  for panel,key in [('original','native'),('matched',k)]:
   for s in ['median','p95','max','max_q975']:
    z=refs.loc[key,s] if key in refs.index else np.nan
    c[panel+'_'+s]=z;c['fold_'+panel+'_'+s]=q/z
  C.append(c)
 A.append(b)
for tag,f in [('LG','LG'),('free_tree','free'),('core_sites','C_core'),('core_blocks','C_core')]:
 d=tab('EF_bootstrap_expanded').rename(columns={'pre_total':'pre'}) if tag=='LG' else tab('EF_additional').query('scenario==@tag')
 assert len(d)==200
 for how,t in B.items():
  for metric,w in {'post_fold':T*d.rho/(t-T),'required_rate':d.pre/(2*(t-T)),**{'age_x'+str(x):T*(1+d.rho/x) for x in X}}.items():
   U.append([tag,f,how,metric,*np.quantile(w,[.025,.5,.975])])
write(A,'04_CHRONOLOGICAL_RESULTS');write(C,'05_RATE_COMPARISONS')
write(pd.DataFrame(U,columns='resampling fit benchmark metric q025 median q975'.split()),'bootstrap_chronology')
p=tab('prior_tail_integral').iloc[0]
m=tab('final_rate_model_validation').groupby('model').inside.sum().to_dict()
z=tab('EF_final_cv').groupby('C').gain_over_C20.sum().to_dict()
prior=dict(older_4=1-p.P_LUCA_le4,mcse=p.SE,calibrations=sorted(cal),bounded=sorted(y),free=sorted(set(g)-y-{246}),m=77)
json.dump(dict(prior=prior,validation_hits=m,cv_over_C20=z),open('build/recheck.json','w'),indent=2)
print(pd.DataFrame(C).query("fit=='C60'").iloc[:,[1,4,6,8,10,12,14,22]].to_string(index=False));print(m,z)
