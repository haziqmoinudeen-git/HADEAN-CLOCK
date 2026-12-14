from ef_clock import *
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
d=Path('runs/EF_scale');d.mkdir(exist_ok=True)
s=Path('scripts/ef_clock.cpp').read_text()
key='  if(it>=0&&(it+1)%thin==0)'
assert s.count(key)==1
(d/'kernel.cpp').write_text(s.replace(key,Path('scripts/scale_moves.inc').read_text()+key))
exe=Path('runs/EF_scale/scaleclock')
subprocess.run(['g++','-O3','-march=native','-std=c++17',d/'kernel.cpp','-o',exe],check=True)
def run(job):
 lab,post,c=job
 name=f'{lab}_{post}_{c}';out=d/(name+'.tsv.gz')
 if out.exists():return
 assert shutil.disk_usage('.').free>10600000000
 seed=512381+2*c+8*list(configs).index(lab)+64*post
 args=[seed,post,50000,40,6250,*configs[lab]]
 with tempfile.TemporaryDirectory(dir=None) as tmp:
  p=Path(tmp)/'trace'
  with p.open('w') as h,(d/(name+'.log')).open('w') as o:
   print(*args,file=o,flush=True)
   z=subprocess.Popen(['/usr/bin/time','-f','%e %U %S %M %x',exe,*map(str,args)],stdout=h,stderr=o)
   print(datetime.now(),name,z.pid,seed,flush=True)
   assert z.wait()==0
  assert len(p.read_bytes().splitlines())==6251
  tmpfile=out.with_suffix('.tmp');tmpfile.write_bytes(gzip.compress(p.read_bytes()));tmpfile.replace(out)
  print('done',name,out.stat().st_size,flush=True)
jobs=[(l,p,c) for p in (0,1) for l in configs if (l.startswith('G') or (p and l in ['U7','U13'])) for c in range(4)]
with ThreadPoolExecutor(1) as pool:list(pool.map(run,jobs))
