from pathlib import Path
import ef_iq as ef, subprocess,sys,shutil
import pandas as pd
w=Path('runs/research2').resolve();w.mkdir(exist_ok=True)
iq='iqtree'
def launch(tag,model,opt,seed,seq='../seq'):
 d=w/tag;d.mkdir(exist_ok=True)
 if (d/'done').exists():return
 assert shutil.disk_usage('.').free>10800000000
 cmd=[iq,'-s',seq,'-m',model,'-seed',str(seed),'-keep-ident','-pre','fit','-redo','-wsl','-wsr']+opt
 (d/'command').write_text(' '.join(cmd))
 with open(d/'console','w') as f:
  p=subprocess.run(['/usr/bin/time','-f','%e\t%U\t%S\t%M\t%x','-o','stats']+cmd,cwd=d,stdout=f,stderr=f)
 if p.returncode: print(tag,(d/'console').read_text()[-350:],flush=True)
 else:(d/'done').write_text(str(sum(x.stat().st_size for x in d.iterdir())))
if __name__=='__main__':
 a=pd.read_table('results/EF_identity.tsv')
 (w/'seq').write_text(''.join('>'+n+'\n'+v+'\n' for n,v in ef.seq.items()))
 ef.Phylo.write(ef.prep(ef.seq),w/'fixed','newick',plain=True)
 for t,cols in [('copies',['copy']),('sides',['copy','side'])]:
  (w/(t+'.nwk')).write_text('('+','.join('('+','.join(g.tip)+')' for _,g in a.groupby(cols))+');')
 (w/'copies.nwk').write_text('('+','.join(a[a['copy']==1].tip)+',('+','.join(a[a['copy']==2].tip)+'));')
 if sys.argv[1]=='profile':
  for k in [10,40,60]:
   launch('C'+str(k),f'LG+C{k}+F+G4',['-te','../fixed'],127731)
 else:
  for tag in (['copies'] if sys.argv[1]=='retry' else ['free','copies','sides','free2']):
   launch(tag,'LG+F+G4',['-alrt','1000','-ninit','10','-ntop','3','-nbest','2','-n','12']+([] if tag.startswith('free') else ['-g','../'+tag+'.nwk']),223401+int(tag=='free2'))
