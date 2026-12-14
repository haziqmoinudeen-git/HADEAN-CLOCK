from ef_search import launch
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
def one(arg):
 k,i=arg;tag=f'C{k}fold{i}'
 print(tag,flush=True);launch(tag,f'LG+C{k}+F+G4',['-te','../fixed'],127731,'../train'+str(i))
 assert Path('runs/research2',tag,'done').exists()
with ThreadPoolExecutor(1) as pool:list(pool.map(one,[(k,i) for k in [60,40] for i in range(3)]))
s=Path('scripts/profile_cv.py').read_text().split('rows=[];sites=[]')[0].replace("'C20pi'+str(j)","tag.split('fold')[0]+'pi'+str(j)").replace('21 if','int(tag[1:3])+1 if')
exec(s)
rows=[]
for k in [40,60]:
 for i in range(3):
  te=np.random.default_rng(67231).permutation(232)[i::3];tr=np.setdiff1d(np.arange(232),te)
  l,ref,_=fit(f'C{k}fold{i}',tr)
  assert np.isfinite(l).all() and abs(l[tr].sum()-ref)<.1
  base=pd.read_table('results/EF_profile_sites.tsv').query('fold==@i').set_index('site').loc[te+1].C20.values
  rows.append([k,i,ref,l[tr].sum(),l[te].sum(),sum(l[te]-base),sum(l[te]>base)])
pd.DataFrame(rows,columns='C fold train recomputed test gain_over_C20 wins'.split()).to_csv('results/EF_final_cv.tsv',sep='\t',index=False)
