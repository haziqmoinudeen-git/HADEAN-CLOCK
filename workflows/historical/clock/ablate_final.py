from pathlib import Path
import subprocess,tempfile,concurrent.futures,io,gzip
exec(Path('scripts/ef_clock_stats.py').read_text().split('a=[];r=[];c=[]')[0])
dest=Path('runs/final_prior');dest.mkdir(exist_ok=True)
# additional never-sampled intermediate calibration nodes
s=Path('runs/EF_scale/kernel.cpp').read_text().replace('if(!atoi(argv[9]))cal[L].type=0;', '''if(!atoi(argv[9]))cal[L].type=0;
if(getenv("DROP"))cal[atoi(getenv("DROP"))].type=0;''').replace('<<err<<"\\n"','<<err<<"\\t"<<age_[267]<<"\\t"<<age_[307]<<"\\t"<<age_[328]<<"\\n"').replace('maxHardError\\n','maxHardError\\tarch\\tcyano\\tother\\n')
import os
cases=[(4.52,0,0),(7,1,0),(13.8,1,0),(7,0,307),(7,0,328),(7,0,267)]
def run(job):
 i,j=job;B,L,k=cases[i];seed=91343+10*i+j;file=dest/f'{seed}.tsv.gz'
 if not file.exists():
  o=subprocess.check_output([w/'a',str(seed),'0','15000','12','4000','2','0',str(B),str(L)],env={**os.environ,**({'DROP':str(k)} if k else {})},stderr=subprocess.DEVNULL)
  file.write_bytes(gzip.compress(o))
 return pd.read_table(file)
with tempfile.TemporaryDirectory(dir=None) as td:
 w=Path(td);(w/'a.cpp').write_text(s)
 subprocess.run(['g++','-O3',w/'a.cpp','-o',w/'a'],check=True)
 with concurrent.futures.ThreadPoolExecutor(1) as pool:
  rows=[]
  for i,x in enumerate(cases):
   dfs=list(pool.map(run,[(i,j) for j in range(4)]))
   for k,name in zip(['dup','luca','arch','cyano','other'],[246,247,267,307,328]):
    y=np.array([df[k] for df in dfs]);rows.append([*x,name,y.mean(),*np.quantile(y,[.025,.5,.975]),*diag(y)])
pd.DataFrame(rows,columns='upper luca_direct drop0 node0 mean q025 median q975 rhat bulk tail'.split()).to_csv('results/isolated_prior_ablations.tsv',sep='\t',index=False)
