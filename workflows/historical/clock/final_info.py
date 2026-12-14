from pathlib import Path
import pandas as pd,numpy as np,re,openpyxl
from scipy.spatial.distance import jensenshannon
D=Path('results')
def read(k):return pd.read_table(D/(k+'.tsv'))
def out(k,x):x.to_csv(D/(k+'.tsv'),index=False,sep='\t')
s=read('clock_recovered');rows=[];probs=[]
for lab,b in s.groupby('lab'):
 for par in ['dup','luca']:
  a=[];q=[]
  for p in [0,1]:
   r=b[(b.param==par)&(b.post==p)].iloc[0]
   x=np.array([pd.read_table(Path('runs')/r.sampler/f'{lab}_{p}_{j}.tsv.gz')[par].values for j in range(4)])
   assert np.isclose(np.median(x),r['median'])
   y=(x>4);se=y.reshape(100,-1).mean(1).std(ddof=1)/10
   q.extend([y.mean(),se,int((~y).sum())]);a.append(x.flatten())
  bins=np.unique(np.quantile(np.ravel(np.concatenate(a)),np.linspace(0,1,41)))
  rows.append([lab,par,np.mean(a[1])-np.mean(a[0]),1-np.var(a[1])/np.var(a[0]),jensenshannon(*[np.histogram(x,bins)[0] for x in a])**2])
  if par=='luca':probs.append([lab,*q,'unreliable exact likelihood and sparse prior tail'])
out('effective_luca_priors',s[(s.param=='luca')&(s.post==0)])
out('luca_prior_posterior_information',pd.DataFrame(rows,columns='lab param mean_shift variance_contraction JS_nats40'.split()))
out('hadean_luca_evidence',pd.DataFrame(probs,columns='lab prior_gt4 prior_SE prior_le4_n approx_gt4 approx_SE approx_le4_n BF_status'.split()))
o=read('official_custom_sampler_comparison');o['param']=o.node.map({'t_n247':'dup','t_n248':'luca'})
out('official_custom_sampler_comparison',o.iloc[:,:10].rename(columns={'mean_PAML':'mean','median_PAML':'median'}).merge(s[s.post==0][['lab','param','median','mean','mcse_mean']],on=['lab','param'],suffixes=('_PAML','_custom')))
base=Path('software/LUCA-divtimes');rows=[]
for folder in sorted((base/'01_PAML').glob('0[2-7]_*')):
 for file in sorted(folder.glob('sum_analyses/*/*/out.txt')):
  for l in file.read_text().splitlines():
   if re.match('t_n(247|248|368) +',l):
    rows.append([folder.name,file.parent.name,l.split()[0],*map(float,re.findall(r'\d+\.\d+',l)[:3]),str(file)])
out('calibration_ablation',pd.DataFrame(rows,columns='configuration model node mean q025 q975 source'.split()))
rows=[]
for sheet in openpyxl.load_workbook(base/'02_ms_figs_tables/STable_7.xlsx',data_only=True).worksheets:
 for a in list(sheet.values)[1:13]:rows.append([sheet.title,a[0],*[v/1000 for v in a[1:4]]])
z=pd.DataFrame(rows,columns='clock analysis mean q025 q975'.split())
assert next(base.glob('03*/*ind*/00*/*ind*/trees/*/*')).read_text()==Path('runs/checked/published_cb/tree').read_text()
out('cross_family_prior_scaling',z.assign(m_published=0,m_noLUCA=77,shared_prior_LUCA_mean=4.426,shared_prior_source='02_MCMCtree 00_prior t_n248'))
rows=[]
for lab,b in [('PUB',4.52),('U7',7),('U13',13.8)]:
 x=np.concatenate([pd.read_table(f'runs/EF_clock/{lab}_0_{j}.tsv.gz').dup.values for j in range(4)])
 rows.append([lab,b,np.median(x),b/2,(x>.99*b).mean(),.01])
out('temporal_normalisation_controls',pd.DataFrame(rows,columns='label B effective_median conditional_normalised_uniform_median effective_last1pct normalised_last1pct'.split()))
a=read('EF_magnitude_draws');z=read('EF_additional');a=pd.concat([a,z[z.scenario=='C20_to_LG']])
assert np.allclose(a.rho,a.pre/(2*a.post)) and (a.exit==0).all()
from scipy.stats import binomtest
rows=[]
for lab,g in a.groupby('scenario'):
 assert g.seed.nunique()==len(g)==200
 for h in [.4897,.7114,.936]:
  k=sum(g.rho>h);rows.append([lab,h,k,len(g),*binomtest(k,len(g)).proportion_ci()])
g=read('selection_max');assert np.allclose(g['max'],g[list('12345')].max(axis=1))
for h in [.4897,.7114,.936]:
 k=sum(g['max']>h);rows.append(['max5',h,k,len(g),*binomtest(k,len(g)).proportion_ci()])
out('final_simulation_audit',pd.DataFrame(rows,columns='scenario threshold k n low high'.split()))
print(read('hadean_luca_evidence').to_string(index=False));print(read('luca_prior_posterior_information').head(8))
