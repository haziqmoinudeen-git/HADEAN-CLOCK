from ef_clock import *
import numpy as np,pandas as pd,re
src=Path('software/paml/src').resolve()
tag='/* calculates prior for times and likelihood for each locus */'
code=(src/'mcmctree.c').read_text()
assert code.count(tag)==1
code=code.replace(tag,tag+'''
 FILE *fp0=fopen("fixed","r"); double junk;
 fscanf(fp0,"%lf%lf%lf%lf",&data.rgene[0],&data.sigma2[0],&junk,&junk);
 for(int k=0;k<491;k++) {
  double rate0; fscanf(fp0,"%lf%lf",&stree.nodes[k].age,&rate0);
  if(k!=246)stree.nodes[k].rates[0]=rate0;
 }
 fclose(fp0);
''').replace('printf("\\nlnL0 = %9.2f\\n", lnL);','if(mcmc.usedata){printf("CHECK %.17g %.17g %.17g\\n",data.lnpT,data.lnpR,lnL);exit(0);}')
rows=[];ctrl=[]
with tempfile.TemporaryDirectory(dir=None) as td:
 w=Path(td);(w/'main.c').write_text(code)
 subprocess.run(['cc','-O3','-I',src,'-w',w/'main.c',src/'tools.o','-lm','-o',w/'test'],check=True)
 base=Path('runs/checked/EF')
 for k,path in [('aln',Path('runs/EF_pruned/aln')),('bv',Path('runs/EF_pruned/out.BV')),('lg',base/'lg')]:
  (w/k).symlink_to(path.resolve())
 for lab,(typ,a,b,direct) in configs.items():
  tree=Path('runs/checked/published_cb/tree').read_text()
  if not direct:tree=re.sub(r'\[#1 B\{[^}]+\}\]','#1',tree).replace('U(4.520,1e-300)',f'U({b},1e-300)' if typ==2 else f'G({a},{b})')
  (w/'tree').write_text(tree)
  ctl=(base/'run.ctl').read_text()+'\nduplication = 1\n'
  for f in sorted(Path('runs/final').glob(lab+'_*')):
   (w/'fixed').write_bytes(f.read_bytes())
   (w/'ctl').write_text(ctl)
   z=subprocess.run([w/'test','ctl'],cwd=w,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
   assert b'CHECK ' in z.stdout,z.stdout[-400:]
   t,r,l=map(float,z.stdout.split(b'CHECK ')[-1].split()[:3])
   mu,v,ct,cl=map(float,f.read_text().splitlines()[0].split())
   lr=np.log(np.delete(np.loadtxt(f,skiprows=1,max_rows=491)[:,1],246))
   cr=(-.5*(np.log(2*np.pi*v)+(lr-np.log(mu)+v/2)**2/v)-lr).sum()
   rows.append([f.name,t,r,l,t-ct,r-cr,l-cl]);print(rows[-1],flush=True)
   pd.DataFrame(rows,columns='state PAML_time PAML_rate PAML_approx diff_time diff_rate diff_approx'.split()).to_csv('results/target_density_agreement.tsv',sep='\t',index=False)
  (w/'ctl').write_text(ctl.replace('usedata = 2 ./bv','usedata = 0').replace('burnin = 20','burnin = 5000').replace('nsample = 20','nsample = 5000').replace('sampfreq = 1','sampfreq = 5'))
  z=subprocess.run([w/'test','ctl'],cwd=w,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
  assert z.returncode==0,z.stdout[-400:]
  df=pd.read_csv(w/'mcmc.txt',sep=r'\s+').tail(5000)
  for j,col in enumerate(['t_n247','t_n248']):
   x=df[col].values
   ctrl.append([lab,col,*np.quantile(x,[.025,.5,.975]),x.mean(),x.reshape(25,-1).mean(1).std(ddof=1)/5,max(abs(df.t_n248-df.t_n368)),sum(df.t_n247>b) if typ==2 else None])
  pd.DataFrame(ctrl,columns='lab node q025 median q975 mean batchSE mirror_diff root_violations'.split()).to_csv('results/official_custom_sampler_comparison.tsv',sep='\t',index=False)
