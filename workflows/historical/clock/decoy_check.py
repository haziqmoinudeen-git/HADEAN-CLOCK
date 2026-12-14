from ef_search import *
q=pd.read_table('results/EF_decoy_screen.tsv')
exclude=set(q[q.best.isin(['eRF3','HBS1','other'])].tip)
a={k:v for k,v in ef.seq.items() if k not in exclude}
(w/'screen.fa').write_text(''.join('>'+n+'\n'+v+'\n' for n,v in a.items()))
ef.Phylo.write(ef.prep(a),w/'screen.nwk','newick',plain=True)
launch('screen','LG+F+G4',['-te','../screen.nwk'],127731,'../screen.fa')
x=ef.score(ef.Phylo.read(w/'screen/fit.treefile','newick'))
pd.DataFrame([[','.join(sorted(exclude)),len(a),*x]],columns='excluded n edge post rho mean1 mean2'.split()).to_csv('results/EF_decoy_sensitivity.tsv',sep='\t',index=False)
print(exclude,x)
