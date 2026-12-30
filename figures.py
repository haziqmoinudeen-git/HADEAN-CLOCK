from analysis import *
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import ScalarFormatter
from matplotlib.patches import Rectangle
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#183446','text.color':'#183446','axes.titleweight':'bold','pdf.fonttype':42,'svg.fonttype':'none'})
base=Path('05_FIGURES')
key=json.loads(Path('09_HANDOVER/KEY_NUMBERS.json').read_text())
df=pd.DataFrame(key['divergence'])
grid=pd.DataFrame(key['grid'])
inv=pd.DataFrame(key['inverse'])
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
fig,(a,b,c)=plt.subplots(1,3,figsize=(8.8,3.2),layout='constrained')
a.axis('off')
a.set(xlim=(-.74,3.55),ylim=(-.35,3.45))
lines=[]
def line(x,y,u,v,color):
    lines.append([x,y,u,v,color])
    a.plot([x,u],[y,v],color=color,lw=2)
for y,d in [(2.55,1),(.65,-1)]:
    line(.12,1.6,1.18,y,red)
    for off,name in [(.44,'Bacteria'),(-.44,'Archaea')]:
        line(1.18,y,2.06,y+off,blue)
        a.text(2.14,y+off,name,va='center',size=8)
    a.scatter(1.18,y,s=32,color=navy,zorder=4)
    a.text(1.1,y+d*.61,'LUCA',ha='center',size=8)

a.annotate('Duplication',xy=(.12,1.6),xytext=(-.6,2.38),arrowprops=dict(arrowstyle='-',color=red,lw=.65),size=8,color=red)
a.text(1.5,1.65,'Mean tip path',color=blue,size=8)
a.text(-.5,.1,'E / 2',color=red,size=8)
fam=df.query("model=='LG'").copy()
fam['label']=labels
fam=fam.sort_values('R')
b.hlines(fam.label,0,fam.R,color='#bad4d8')
b.hlines(fam.label,fam.lower,fam.upper,color=blue,lw=1.5)
b.scatter(fam.R,fam.label,color=blue,zorder=3)
b.axvline(1,color='grey',ls=':')
b.set(xlim=(0,1.4),xlabel='Ancestral / subsequent')
for j,x in enumerate(fam.R):
    b.text(fam.upper.iloc[j]+.03,j,f'{x:.3f}',va='center',size=8)
mods=df.iloc[5:9].copy()
mods['gain']=[v-key['heldout']['LG'] for v in key['heldout'].values()]
c.axhline(1,ls=':',color='grey')
c.plot(mods.model,mods.R,'o-',color=red)
lo,hi=key['LG95']
c.vlines(0,lo,hi,color=navy)
c.set(ylim=(0,1.42),xlabel='EF model  •  fixed tree',ylabel='Ancestral / subsequent')
for j,x in enumerate(mods.R):
    c.text(j+.08,x+.12,f'{x:.3f}',ha='center',size=8,bbox=dict(facecolor='white',edgecolor='none',pad=.3))
c.margins(x=.19)
draw('1',[a,b,c],['A   Two copies','B   Five pairs · LG','C   Profile mixtures'],dict(A=pd.DataFrame(lines,columns='x y u v color'.split()),B=fam,C=mods.assign(low=[lo,None,None,None],high=[hi,None,None,None])))
g=grid.query("model=='C60'")
h=g.query("originMa==4330 and delayMyr==0 and lucaMa%100==0 and lucaMa>=3800")
fig,(a,b,c)=plt.subplots(1,3,figsize=(9.2,3.65),layout='constrained',gridspec_kw={'width_ratios':[1.3,1.1,1]})
p=g[(g.delayMyr==0)&(g.originMa%40==0)].pivot(index='originMa',columns='lucaMa',values='fold')
a.set_facecolor('#dedfe1')
im=a.pcolormesh(p.columns/1000,p.index/1000,p,cmap='YlOrRd',norm=LogNorm(3,180),shading='nearest')
a.axvline(4.031,color=navy,ls=':',lw=1)
a.scatter([4.2],[4.36],marker='*',s=95,color=navy)
a.set(xlabel='LUCA age (Ga)',ylabel='Starting age (Ga)',xticks=[3.5,3.8,4.1,4.3],yticks=[4,4.2,4.36,4.56])
bar=fig.colorbar(im,ax=a,location='bottom',ticks=[3,10,30,100],format=ScalarFormatter(),pad=.04,aspect=24)
bar.ax.minorticks_off()
bar.set_label('Required fold change')
rates=pd.DataFrame(key['benchmarks'])
for j,x in enumerate([*rates.fold,*h.fold]):
    color=blue if j<2 else '#796288' if j<5 else red
    b.scatter(x,j,color=color,marker='o' if j<2 else 'D' if j<5 else 's')
    b.text(x*1.22,j,f'{x:.3g}',va='center',fontsize=8,color=color)
b.set_yticks(range(len(rates)+len(h)),['Buchnera','Mitochondrion','Cambrian','Mutation','mt / nuclear',*[f'EF   {t/1000:.2f} Ga' for t in h.lucaMa]])
b.set(xscale='log',xlim=(1,480),xlabel='Fold change',xticks=[1,10,100])
b.xaxis.set_major_formatter(ScalarFormatter())
b.invert_yaxis()
b.axhline(4.5,color='silver',lw=.7)
z=inv.query("model=='C60' and lucaMa==4200")
c.loglog(z.assumedFold,z.requiredMyr,'o-',color=navy)
c.axhline(130,color=red,ls='--')
c.text(1.2,147,'130 Myr',color=red)
c.set(xlabel='Assumed fold change',ylabel='Required time (Myr)',xticks=[1,5,20,100],yticks=[50,100,500,1000,5000])
for axis in [c.xaxis,c.yaxis]:
    axis.set_major_formatter(ScalarFormatter())
draw('2',[a,b,c],['A   Available window','B   Rate comparisons','C   LUCA at 4.20 Ga'],dict(A=g[(g.delayMyr==0)&(g.originMa%40==0)],B=h,Brefs=rates,C=z))
fig,axes=plt.subplots(2,2,figsize=(7.6,5.6),layout='constrained')
x,y,u,v=axes.flat
boot=read('EF_bootstrap_expanded')
x.hist(boot.rho,bins=22,color=blue)
x.set(xlabel='LG ratio',ylabel='Replicates')
fits=read('EF_structure_fits').iloc[:4]
y.barh(['Full','GTPase','Core','Strict'],fits.rho,color=blue)
y.set_xlabel('LG ratio')
u.bar(list(key['heldout']),mods.gain,color=navy)
u.set_ylabel('Held-out gain over LG (nats)')
for m,color in zip(['LG','C60'],[blue,red]):
    d=grid.query("model==@m and family=='EF_Tu_G' and originMa==4330 and lucaMa==4200")
    v.plot(d.delayMyr,d.fold,'o-',color=color,label=m)
    if m=='LG':
        v.fill_between(d.delayMyr,d.low,d.high,alpha=.2)
v.set(xlabel='Delay (Myr)',ylabel='Required fold change',ylim=(0,180))
v.legend()
draw('S1',list(axes.flat),['A   Site resampling','B   Structural masks','C   Prediction','D   Delay at 4.33 / 4.20 Ga'],dict(A=boot,B=fits,C=mods,D=grid.query('originMa==4330 and lucaMa==4200')))
from matplotlib.collections import LineCollection
fig,axes=plt.subplots(1,5,figsize=(9.5,4.2),layout='constrained')
pal={'Bacteria':blue,'Archaea':red,'Eukarya':navy,'Organelle':'#aaa499'}
tree_rows=[]
for part,(ax,name) in enumerate(zip(axes,['ATP synthase','EF-Tu / G','LeuRS / ValRS','SRP / receptor','TyrRS / TrpRS']),1):
    tree=Phylo.read(f'03_PHYLOGENETICS/{part}_LG.nwk','newick')
    grp=read('sequence_manifest')
    names=grp[grp.family==df.iloc[part-1].family].set_index('tip').domain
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
fig,axes=plt.subplots(1,2,figsize=(7.2,3.2),layout='constrained')
a,b=axes
ref=read('refits').pivot(index='part',columns='arm',values='R')
for x,marker,color in zip(['LG','LG+C20','pairs','occupied','nni'],['o','s','+','x','^'],[navy,red,'#75518c',blue,'#ad7623']):
    a.scatter(ref[x],range(5),s=24,marker=marker,label=x,color=color)
a.set_yticks(range(5),['ATP','EF','Leu / Val','SRP','Tyr / Trp'])
a.set(xlabel='Ancestral / subsequent',xlim=(0,1.02),ylim=(-.5,4.5))
a.legend(loc='upper right',ncol=2,fontsize=7)
q=grid.query("model=='C60' and originMa==4330")
for d,color in zip(sorted(q.delayMyr.unique()),['#183446','#187b92','#806187','#c74726','#965600']):
    u=q[q.delayMyr==d]
    b.semilogy(u.lucaMa/1000,u.fold,color=color,marker='.',label=str(d))
b.legend(title='Delay (Myr)',fontsize=7,title_fontsize=8)
b.set(xlabel='LUCA age (Ga)',ylabel='Required fold change')
draw('S3',axes,['A   Family sensitivity','B   EF starting at 4.33 Ga'],dict(A=ref.reset_index(),B=q))
