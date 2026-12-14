from pathlib import Path
import numpy as np,pandas as pd,subprocess,tempfile,concurrent.futures
d=Path('runs/final');d.mkdir(exist_ok=True)
def run(lab):
 a=Path('runs/EF_clock' if lab=='PUB' else 'runs/EF_scale')
 f=a/(lab+'_1_0')
 args=f.with_suffix('.log').read_text().splitlines()[0].split()
 trace=pd.read_csv(f.with_suffix('.tsv.gz'),sep='\t')
 n=1000;ix=[int(k)+1 for k in trace.dup[:n].sub(trace.dup[:n].quantile(.5)).abs().nsmallest(1).index]+[trace.dup[:n].idxmin()+1,trace.dup[:n].idxmax()+1]
 args[4]=str(max(ix))
 s=(Path('scripts/ef_clock.cpp') if lab=='PUB' else a/'kernel.cpp').read_text()
 with tempfile.TemporaryDirectory(dir=None) as td:
  w=Path(td);tag='assert(err<1e-9);'
  s=s.replace(tag,tag+'''
   int ii=(it+1)/thin;
   if('''+'||'.join('ii=='+str(i) for i in ix)+'''){
    ofstream o("runs/final/'''+lab+'''_"+to_string(ii));
    o<<setprecision(17)<<exp(mu)<<" "<<var<<" "<<t<<" "<<ll<<endl;
    for(int j=0;j<N;j++)o<<age_[grp[j]]<<" "<<rate[j]<<endl;
    for(double x:b)o<<x<<endl;
   }
''')
  (w/'a.cpp').write_text(s)
  subprocess.run(['g++','-O3','-march=native',w/'a.cpp','-o',w/'a'],check=True)
  print(lab,args,ix,flush=True)
  out=subprocess.check_output([w/'a',*args])
  assert out==b''.join(subprocess.check_output(['gzip','-dc',f.with_suffix('.tsv.gz')]).splitlines(keepends=True)[:int(args[4])+1])
with concurrent.futures.ThreadPoolExecutor(1) as p:list(p.map(run,['PUB','U7','U13','G2b50','G2b25','G4b50']))
