"""Compile 4.10.7 read-only instrumentation and reproduce historical E pilot."""
from pathlib import Path
import tempfile,subprocess,os,gzip,re
src=Path('software/paml/src').resolve()
d=Path('runs/EF_clock')
code=(src/'mcmctree.c').read_text()
tag='printf("\\nlnL0 = %9.2f\\n", lnL);'
assert code.count(tag)==1
code=code.replace(tag,tag+r'''
 if(getenv("PRB")){
    FILE *o=fopen("probe","w");
    fprintf(o,"%d %d %d %.17g %.17g %.17g %.17g %.17g\n",stree.nspecies,com.ns,stree.duplication,data.lnpT,data.lnpR,lnL,data.rgene[0],data.sigma2[0]);
    for(int j=0;j<stree.nnode;j++){
       double *p=stree.nodes[j].pfossil;
       fprintf(o,"%d %d %d %d %d %.17g %.17g %.17g %.17g %.17g %.17g\n",j,stree.nodes[j].father,(int)stree.nodes[j].label,stree.nodes[j].fossil,stree.nodes[j].usefossil,p[0],p[1],p[2],p[3],stree.nodes[j].age,j==stree.root?0.:stree.nodes[j].rates[0]);
    }
    for(int j=0;j<tree.nnode;j++) fprintf(o,"%d %d %d %d\n",j,nodes[j].father,nodes[j].ipop,j==tree.root?-1:nodes[j==nodes[tree.root].sons[1]?nodes[tree.root].sons[0]:j].ibranch);
    fclose(o);exit(0);
 }
 ''')
tag='lnacceptance += lnLd;\n\n      if (lnacceptance >= 0 || rndu() < exp(lnacceptance)) {'
print(code.count(tag))
i=code.index(tag,code.index('int UpdateTimes(double *lnL, double steplength[], char accept[])\n{'))
code=code[:i]+code[i:].replace(tag,r'''lnacceptance += lnLd;
      int yes_diag=lnacceptance >= 0 || rndu() < exp(lnacceptance);
      if(is==stree.root)printf("\nAUDIT %.16g %.16g %.16g %.16g %.16g %.16g %d\n",t,tnew,data.lnpT,lnpTnew,lnLd,lnacceptance,yes_diag);
      if(yes_diag) {''',1)
with tempfile.TemporaryDirectory(dir=None) as td:
 w=Path(td);(w/'probe.c').write_text(code)
 subprocess.run(['cc','-O3','-w','-I',src,w/'probe.c',src/'tools.o','-lm','-o',w/'diag'],check=True)
 for n in ['EF','E_7_0_1']:
  base=Path('runs/checked')/n
  for f in ['lg','tree','aln','bv']:
   t=base/f
   if n=='EF':
    if f in ['aln','bv']:t=Path('runs/EF_pruned')/('aln' if f=='aln' else 'out.BV')
    if f=='tree':t=Path('runs/checked/published_cb/tree')
   (w/f).unlink(missing_ok=True);(w/f).symlink_to(t.resolve())
  ctl=(base/'run.ctl').read_text()
  if n=='EF':ctl+='\nduplication = 1\n'
  else:ctl=ctl.replace('nsample = 100','nsample = 5')
  (w/'run.ctl').write_text(ctl)
  s=subprocess.check_output([w/'diag','run.ctl'],cwd=w,env={**os.environ,**({'PRB':'1'} if n=='EF' else {})}).decode()
  if n=='EF':(d/'probe').write_bytes((w/'probe').read_bytes())
  else:
   rows=re.findall(r'AUDIT (.*)',s)
   (d/'pilot_root.tsv').write_text('old new prior prior_new deltaL log_accept accepted\n'+'\n'.join(rows)+'\n')
   print(rows[:2],rows[-1:])
   print((w/'mcmc.txt').read_text().splitlines()[1][:64])
