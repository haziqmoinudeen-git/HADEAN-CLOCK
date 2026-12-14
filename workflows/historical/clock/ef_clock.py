from pathlib import Path
import subprocess,tempfile,shutil,gzip,os
configs={'PUB':[2,0,4.52,1],'U7':[2,0,7,0],'U13':[2,0,13.8,0],'G2b50':[4,2,.5,0],'G2b25':[4,2,.25,0],'G4b50':[4,4,.5,0]}
d=Path('runs/EF_clock')
if __name__=='__main__':
 with tempfile.TemporaryDirectory(dir=None) as td:
  w=Path(td)
  subprocess.run(['g++','-O3','-std=c++17','-march=native','scripts/ef_clock.cpp','-o',w/'efclock'],check=True)
  for post in [0,1]:
   for lab,args in configs.items():
    for chain in range(4):
     name=f'{lab}_{post}_{chain}'
     out=d/(name+'.tsv.gz')
     if out.exists():continue
     assert shutil.disk_usage('.').free>10_600_000_000
     seed=2331221+2*chain+8*list(configs).index(lab)+64*post
     cmd=[seed,post,10000,10,4000,*args]
     with (w/'trace').open('w') as h,(d/(name+'.log')).open('w') as o:
      print(*cmd,file=o,flush=True)
      subprocess.run(['/usr/bin/time','-f','%e %U %S %M %x',w/'efclock',*map(str,cmd)],stdout=h,stderr=o,check=True)
     out.write_bytes(gzip.compress((w/'trace').read_bytes()))
     print(name,flush=True)
