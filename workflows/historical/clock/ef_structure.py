"""Structure-supported site selection using two pairs of experimental structures."""
import gzip,sys,subprocess,re,os,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from Bio import Align,SeqIO
from Bio.SeqUtils import seq1
from collections import Counter
import ef_iq as ef
D=Path('data/EF_structure'); W=Path(sys.argv[1]).resolve(); O=Path('results')
T=W/'usr/bin/TMalign'; mafft=W/'usr/bin/mafft'; iq=sys.argv[2]
def readpdb(id):
 lines=gzip.open(D/(id+'.pdb.gz'),'rt').readlines()
 seq=seq1(''.join(''.join(l.split()[4:]) for l in lines if l.startswith('SEQRES') and l[11]=='A'))
 ca={int(l[22:26]):l for l in lines if l.startswith('ATOM') and l[21]=='A' and l[12:16].strip()=='CA' and l[16] in ' A'}
 assert all(seq[i-1]==seq1(l[17:20]) for i,l in ca.items())
 return seq,ca
pdb={id:readpdb(id) for id in ['1EFC','1FNM','1DAR']}
assert pdb['1FNM'][0][:391]==pdb['1DAR'][0][:391]
def segment(id,domain):
 vals=[(1,200),(208,295)] if id=='1EFC' else [(1,280),(289,391)]
 lo,hi=vals[domain-1]
 return [i for i in range(lo,hi+1) if id=='1EFC' or not (158<=i<=253)]
def pairs(id,domain):
 lists=[];files=[]
 for s in ['1EFC',id]:
  path=W/(s+str(domain)+'.pdb')
  ca=pdb[s][1]
  ids=[i for i in segment(s,domain) if i in ca];lists.append(iter(ids))
  path.write_text(''.join(ca[i] for i in ids)+'TER\nEND\n');files.append(path)
 out=subprocess.check_output([T,*files],text=True)
 (D/(id+str(domain)+'_TMalign.txt')).write_text(out)
 a,marker,b=out.strip().splitlines()[-3:]
 assert len(a)==len(b)==len(marker)
 hits={}
 for x,m,y in zip(a,marker,b):
  i=next(lists[0]) if x!='-' else None;j=next(lists[1]) if y!='-' else None
  if i and j:hits[i,j]=m
 return hits
matches={id:pairs(id,1)|pairs(id,2) for id in ('1FNM','1DAR')}
paths=pd.read_table(O/'checked_paths.tsv.gz')
bac=paths[(paths.family=='EF_Tu_G')&(paths.domain=='Bacteria')&(paths.occupancy>0)]
def map_to(copy,pdbid):
 ref=pdb[pdbid][0]; sites=[Counter() for _ in range(232)]
 align=Align.PairwiseAligner(mode='global',substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.1)
 align.end_deletion_score=0
 a=bac[bac['copy']==copy].tip.tolist()
 for name in a:
  seq=ef.seq[name];cols=[i for i,c in enumerate(seq) if c!='-']
  match=align.align(ref,seq.replace('-',''))[0]
  for i,j in match.indices.T:
   if min(i,j)>=0:sites[cols[j]][i+1]+=1
 mode=lambda c:c.most_common(1)[0] if c else (0,0)
 return [(mode(c)[0],mode(c)[1]/len(a)) for c in sites]
def occup(copy,i):return np.mean([v[i]!='-' for k,v in ef.seq.items() if k.endswith('_'+str(copy))])
rows=[]
for i,((x,q),(y,r)) in enumerate(zip(map_to(1,'1EFC'),map_to(2,'1FNM'))):
 domain=next((d for d in [1,2] if x in segment('1EFC',d) and y in segment('1FNM',d)),0)
 rows.append(dict(site=i+1,tu_pos=x,g_pos=y,tu_support=q,g_support=r,tu_occ=occup(1,i),g_occ=occup(2,i),domain=domain,fnm=matches['1FNM'].get((x,y),'-'),dar=matches['1DAR'].get((x,y),'-')))
mapping=pd.DataFrame(rows)
mapping.to_csv(O/'EF_structure_map.tsv',sep='\t',index=False)
print(mapping.groupby(['domain','fnm','dar']).size())
domain=mapping.domain.to_numpy()
supports=mapping[['tu_support','g_support']].min(axis=1).to_numpy()
occupancy=mapping[['tu_occ','g_occ']].min(axis=1).to_numpy()
core=((mapping.fnm==':')&(mapping.dar==':')).to_numpy()&(supports>=.5)&(domain>0)
strict=core&(supports>=.8)&(occupancy>=.95)
broad=(domain>0)&(supports>=.5)
masks={'B_GTPase':broad&(domain==1),'C_core':core,'D_confident':strict,'I_II_shared':broad,'II_only':broad&(domain==2),'I_core':core&(domain==1),'II_core':core&(domain==2),'core_complement':~core,'high_occupancy':occupancy>=.95,'C_terminal':(mapping.tu_pos>=300)&(mapping.g_pos>=404)&(supports>=.5),'through_II':(mapping.tu_pos<300)&(mapping.g_pos<404)}
for j in range(6):
 masks['drop_bin'+str(j+1)]=~np.isin(np.arange(232),np.array_split(np.arange(232),6)[j])
for k,v in masks.items():mapping[k]=v
mapping.to_csv(O/'EF_structure_map.tsv',sep='\t',index=False)
outdir=Path('runs/EF_structure');outdir.mkdir(exist_ok=True)
tree=outdir/'topo'
ef.Phylo.write(ef.prep(ef.seq),tree,'newick',plain=True)
def subset(a,mask):
 return {n:''.join(s[i] for i in np.where(mask)[0]) for n,s in a.items()}
def fasta(a):
 return ''.join('>'+n+'\n'+s+'\n' for n,s in a.items())
stats=O/'EF_structure_resources.tsv'
stats.write_text('subset\tseed\twall_s\tuser_s\tsystem_s\tpeak_KiB\texit\twork_bytes\n')
def timed(k,seed,cmd,w,stdout,stderr):
 code=subprocess.call(['/usr/bin/time','-o','time','-f','%e\t%U\t%S\t%M\t%x']+cmd,cwd=w,stdout=stdout,stderr=stderr)
 size=sum(f.stat().st_size for f in w.iterdir())
 with stats.open('a') as f:print(k,seed,(w/'time').read_text().strip(),size,sep='\t',file=f)
 assert code==0,(k,code)
base=pd.read_table(O/'EF_iq.tsv').iloc[0].to_dict()
rows=[dict(subset='A_original',**base)]
def fit(k,a,model='LG+F+G4'):
 assert set(a)==set(ef.seq)
 assert all(seq.strip('-') for seq in a.values()),[k,[t for t,s in a.items() if not s.strip('-')]]
 w=outdir/k;w.mkdir(exist_ok=True)
 (w/'aln').write_text(fasta(a))
 seed=127731
 cmd=[iq,'-s','aln','-te','../topo','-m',model,'-seed',str(seed),'-keep-ident','-pre','fit','-redo']
 with (w/'log').open('w') as f:timed(k,seed,cmd,w,f,subprocess.STDOUT)
 ll=float(re.search(r'Log-likelihood of the tree:\s*([-0-9.]+)',(w/'fit.iqtree').read_text())[1])
 edge,post,rho,m1,m2=ef.score(ef.Phylo.read(w/'fit.treefile','newick'))
 rows.append(dict(subset=k,model=model,filter=k,tips=len(a),sites=len(next(iter(a.values()))),lnL=ll,pre_total=edge,post=post,rho=rho,mean1=m1,mean2=m2))
 pd.DataFrame(rows).to_csv(O/'EF_structure_fits.tsv',sep='\t',index=False)
 print(k,rows[-1]['sites'],edge,post,rho,flush=True)
for k,v in masks.items():fit(k,subset(ef.seq,v))
w=outdir/'mafft';w.mkdir(exist_ok=True)
(w/'raw').write_text(fasta({k:v.replace('-','') for k,v in ef.seq.items()}))
os.environ['MAFFT_BINARIES']=str(W/'usr/lib/mafft/lib/mafft')
os.environ['TMPDIR']=str(W)
with (w/'aligned').open('w') as f,(w/'log').open('w') as e:
 timed('mafft','deterministic',[mafft,'--thread','1','--retree','2','--maxiterate','0','--amino','raw'],w,f,e)
a={x.id:str(x.seq).upper() for x in SeqIO.parse(w/'aligned','fasta')}
assert all(a[k].replace('-','')==v.replace('-','') for k,v in ef.seq.items())
mask=np.min([np.mean(np.array([list(v) for k,v in a.items() if k.endswith(s)])!='-',axis=0) for s in ['1','2']],axis=0)
for cutoff in [.5,.8]:fit('E_MAFFT'+str(int(100*cutoff)),subset(a,mask>=cutoff))
fit('C_core_C20',subset(ef.seq,core),'LG+C20+F+G4')
