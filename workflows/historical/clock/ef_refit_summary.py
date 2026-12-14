from ef_iq import *
import pandas as pd
df=pd.read_csv('results/EF_iq.tsv',sep='\t')
df['program']='IQ-TREE 1.6.12'
rows=[]
for folder,model in [('lg','LG+F+G4'),('wag','WAG+F+G4'),('LGconstant','LG+F')]:
    text=(Path('runs/EF_cod')/folder/'tmp0001.out').read_text()
    ll=float(re.search(r'lnL\(ntime:.*?\):\s*([-0-9.]+)',text)[1])
    t=Phylo.read(StringIO(next(i for i in text.splitlines() if i.startswith('(') and 'Methanocaldococcus' in i and ':' in i)),'newick')
    rows.append([model,'including_empty_diagnostic',246,232,ll,*score(t),'CODEML 4.10.7'])
    for name in raw.keys()-seq.keys():t.prune(name)
    rows.append([model,'observed_paths',197,232,ll,*score(t),'CODEML 4.10.7'])
df=pd.concat([df,pd.DataFrame(rows,columns=df.columns)],ignore_index=True)
df[df['filter']!='shared80'].to_csv('results/EF_substitution_model_sensitivity.tsv',sep='\t',index=False)
df[(df.program=='IQ-TREE 1.6.12') & (df.model=='LG+F+G4')].to_csv('results/EF_alignment_sensitivity.tsv',sep='\t',index=False)
