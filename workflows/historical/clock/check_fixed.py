from pathlib import Path
from io import StringIO
from Bio import Phylo
import pandas as pd,numpy as np,subprocess,tempfile,re
e=Path('software/paml/src/codeml').resolve()
d=Path('runs/EF_pruned')
s=(d/'tmp0001.ctl').read_text().replace('tmp0001.txt','aln').replace('getSE = 2','getSE = 0').replace('fix_alpha = 0','fix_alpha = 1').replace('alpha = 0.5','alpha = 1.00935')+'\nfix_blength = 2\ncleandata = 0\n'
z=pd.read_table('results/exact_approximate_likelihood_comparison.tsv');rows=[]
with tempfile.TemporaryDirectory(dir=None) as td:
 w=Path(td);(w/'ctl').write_text(s);(w/'lg').symlink_to(Path('runs/checked/EF/lg').resolve());(w/'aln').symlink_to((d/'aln').resolve())
 t=Phylo.read(StringIO((d/'out.BV').read_text().splitlines()[3]),'newick')
 for r in z.itertuples():
  b=np.loadtxt(Path('runs/final')/r.state,skiprows=492)
  for c,x in zip(list(t.find_clades())[1:],b):c.branch_length=x
  f=StringIO();Phylo.write(t,f,'newick',format_branch_length='%.15f')
  (w/'tmp0001.trees').write_text('197 1\n'+f.getvalue())
  proc=subprocess.run([e,'ctl'],cwd=w,input=b'\n',stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=12)
  out=(w/'tmp0001.out').read_text()
  m=re.search(r'lnL\(ntime:.*?\):\s*([-0-9.]+)',out)
  assert m,(proc.stdout[-300:],out[-200:])
  ll=float(m[1]);rows.append([r.state,ll,r.exact_MLE+r.exact_delta,ll-r.exact_MLE-r.exact_delta])
  print(rows[-1],flush=True)
pd.DataFrame(rows,columns='state CODEML pruning difference'.split()).to_csv('results/EF_fixed_check.tsv',sep='\t',index=False)
