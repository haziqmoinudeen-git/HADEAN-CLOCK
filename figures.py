from analysis import *
from matplotlib import pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import ScalarFormatter
from matplotlib.patches import Rectangle
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#183446','text.color':'#183446','axes.titleweight':'bold','pdf.fonttype':42,'svg.fonttype':'none'})
base=Path('05_FIGURES')




navy='#193952'
blue='#126f84'
red='#b74523'
labels=['EF-Tu / G','ATP synthase','LeuRS / ValRS','SRP / receptor','TyrRS / TrpRS']
def draw(number,axes,names,source):
    fig=axes[0].figure
    folder=base/('main' if number.isdigit() else 'supplementary')
    for ax,title in zip(axes,names):
        ax.set_title(title,loc='left',pad=12,fontsize=10)
    fig.canvas.draw()
    for ext in ['pdf','svg','png','tiff'] if number.isdigit() else ['pdf','png']:
        fig.savefig(folder/f'Figure{number}.{ext}',dpi=400 if ext=='tiff' else 320,bbox_inches='tight',pad_inches=.12,**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
    if number.isdigit():
        for l,ax in zip('ABC',axes):
            box=ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.dpi_scale_trans.inverted()).padded(.08)
            fig.savefig(base/'panels'/f'{number}{l}.pdf',bbox_inches=box)
    for tag,frame in source.items():
        save(frame,base/'source_data'/f'{number}{tag}.tsv')
    plt.close(fig)
from matplotlib.collections import LineCollection
fig,axes=plt.subplots(1,5,figsize=(9.5,4.2),layout='constrained')
pal={'Bacteria':blue,'Archaea':red,'Eukarya':navy,'Organelle':'#aaa499'}
tree_rows=[]
for part,(ax,name) in enumerate(zip(axes,['ATP synthase','EF-Tu / G','LeuRS / ValRS','SRP / receptor','TyrRS / TrpRS']),1):
    tree=Phylo.read(f'03_PHYLOGENETICS/{part}_LG.nwk','newick')
    grp=read('sequence_manifest')
    names=grp[grp.family==grp.family.unique()[part-1]].set_index('tip').domain
    split=next(n for n in tree.get_nonterminals() if any({v.name for v in n.get_terminals()}=={z for z in names.index if z.endswith(code)} for code in ['_1','_2']))
    tree.root_with_outgroup(split,outgroup_branch_length=split.branch_length/2)
    tree.ladderize()
    depth=tree.depths()
    ys={n:j for j,n in enumerate(tree.get_terminals())}
    segments=[]
    for v in tree.get_nonterminals(order='postorder'):
        tab=[ys[w] for w in v]
        ys[v]=np.mean(tab)
        segments.append([(depth[v],min(tab)),(depth[v],max(tab))])
        for w in v:
            segments.append([(depth[v],ys[w]),(depth[w],ys[w])])
    ax.add_collection(LineCollection(segments,linewidths=.4,color=navy))
    end=max(depth.values())
    for v in tree.get_terminals():
        ax.plot(end*1.06,ys[v],'s',ms=1.9,c=pal[names[v.name]],mec='none')
        tree_rows.append([part,v.name,ys[v],depth[v],names[v.name]])
    ax.set(ylim=(-3,len(names)+2),xlim=(-.05,end*1.13),yticks=[],xlabel='Subs / site')
    ax.spines['left'].set_visible(False)
draw('S2',axes,['ATP synthase','EF-Tu / G','LeuRS / ValRS','SRP / receptor','TyrRS / TrpRS'],dict(paths=pd.DataFrame(tree_rows,columns='part tip index midpointPath domain'.split())))
