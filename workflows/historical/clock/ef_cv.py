from ef_search import *
import numpy as np
a=np.random.default_rng(67231).permutation(232)
for fold in range(3):
 mask=sorted(np.delete(a,np.arange(fold,232,3)))
 s=w/('train'+str(fold))
 s.write_text(''.join('>'+n+'\n'+''.join(v[i] for i in mask)+'\n' for n,v in ef.seq.items()))
 for name,m in [('LG','LG+F+G4'),('C20','LG+C20+F+G4')]:
  launch(name+'fold'+str(fold),m,['-te','../fixed'],127731,'../'+s.name)
