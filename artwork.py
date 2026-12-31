"""Publication compositions at 180 mm. Only retained molecular distances and analytic chronology."""
from analysis import *
from matplotlib import pyplot as plt
from matplotlib.patches import Polygon,Rectangle
from matplotlib.font_manager import findfont,FontProperties

from matplotlib.transforms import Bbox
import os,math,sys
from PIL import Image
plt.rcParams.update({'font.family':'Liberation Sans','font.size':8,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'hadean-profiles','text.color':'#202D34','axes.unicode_minus':True})
findfont(FontProperties(family='Liberation Sans'),fallback_to_default=False)
ink='#202D34'
teal='#106D70'
slate='#536872'
ochre='#99621C'
grey='#82939B'
pale='#D8E1E3'
wash='#ECF4F3'
dark='#0B5658'
pool='#B8DBD7'
warm='#FAF4E9'
base=Path('05_FIGURES')
src=base/'source_data'
parts={2:'EF-Tu / EF-G',5:'TyrRS / TrpRS',4:'SRP / receptor',1:'ATP synthase',3:'LeuRS / ValRS'}
simple={2:'EF-Tu / EF-G',5:'Tyr / Trp',4:'SRP / receptor',1:'ATP synthase',3:'Leu / Val'}
suffix=['LG','C10','C20','C40','C60']
def tbl(n):
    return pd.read_table(tables/f'S{n:02}.tsv')
full=tbl(36)
selected=full[full.primary].set_index('part').loc[list(parts)].copy()
selected['label']=list(parts.values())
selected['abbr']=selected.model.str.split('+').str[-1]
panel=tbl(33)
cv=tbl(32)
grid=tbl(13)
inverse=tbl(14)
boot=tbl(35)
sc=tbl(29)
rates=tbl(15)
mark={2:'D',5:'o',4:'s',1:'^',3:'v'}
def paper(h,w=180):
    global fig,ax,W,H
    W,H=w,h
    fig=plt.figure(figsize=(w/25.4,h/25.4),dpi=150)
    ax=fig.add_axes([0,0,1,1],xlim=(0,W),ylim=(H,0))
    ax.set_axis_off()
def label(x,y,s,c=ink,size=8,bold=False,align='left',rotation=0,**kw):
    return ax.text(x,y,s,ha=align,va='center',fontsize=size,color=c,weight='bold' if bold else 'normal',rotation=rotation,zorder=10,**kw)
def rule(x,y,u,v,c=pale,lw=.6,style='-',z=2):
    ax.plot([x,u],[y,v],color=c,lw=lw,ls=style,zorder=z,solid_capstyle='butt')
def connect(x,y,c=teal,lw=1.5,style='-',z=3):
    ax.plot(x,y,color=c,lw=lw,ls=style,zorder=z,solid_capstyle='round',solid_joinstyle='round')
def rect(x,y,w,h,c=wash,z=0):
    ax.add_patch(Rectangle((x,y),w,h,fc=c,ec='none',zorder=z))
def point(x,y,c=teal,m='o',s=4,open=False,z=6):
    ax.plot(x,y,marker=m,markersize=s,color=c,mec=c,mfc='white' if open else c,mew=.95,ls='none',zorder=z)
def heading(ch,x,y,name):
    label(x,y,ch,ink,11,True)
    label(x+7,y,name,ink,9.1,True)
def span(a,b,l,r,log=False):
    fn=np.log if log else np.asarray
    return lambda x:l+(r-l)*(fn(x)-fn(a))/(fn(b)-fn(a))
def axis(x1,x2,y,x,ticks,unit,fmt=str):
    rule(x1,y,x2,y,grey,.75)
    for t in ticks:
        u=x(t)
        rule(u,y,u,y+1.1,grey,.65)
        label(u,y+3.7,fmt(t),slate,7.25,False,'center')
    if unit:label((x1+x2)/2,y+8.6,unit,ink,8,False,'center')
def segment(x1,x2,y,c,width=.95):
    rule(x1,y,x2,y,c,width)
    for u in [x1,x2]:
        rule(u,y-1.25,u,y+1.25,c,width)
def done(n,crops=None,design=None):
    fig.canvas.draw()
    rr=fig.canvas.get_renderer()
    boxes=[]
    for a in ax.texts:
        b=a.get_window_extent(rr)
        if b.x0<-.2 or b.x1>fig.bbox.x1+.2 or b.y0<-.2 or b.y1>fig.bbox.y1+.2:
            print('bounds',n,a.get_text(),np.round(b.bounds))
        for t,q in boxes:
            if b.shrunk(1,1).overlaps(q) and Bbox.intersection(b,q).width>2 and Bbox.intersection(b,q).height>2:
                print('contact',n,t,a.get_text())
        boxes.append((a.get_text(),b))
    if design:
        fig.savefig(Path('external')/f'design{n}{design}.png',dpi=160,facecolor='white')
    else:
        target=base/('main' if n.isdigit() else 'supplementary')/('Figure'+n)
        for ext in (['pdf','svg','png'] if n.isdigit() else ['pdf','png']):
            fig.savefig(target.with_suffix('.'+ext),dpi=550 if n.isdigit() else 350,facecolor='white',metadata={'Creator':'HADEAN CLOCK'} if ext=='pdf' else None)
        if n.isdigit():
            with Image.open(target.with_suffix('.png')) as p:
                p.convert('RGB').save(target.with_suffix('.tiff'),compression='tiff_lzw',dpi=(600,600))
        for pid,box in (crops or {}).items():
            x,y,u,v=box
            fig.savefig(base/'panels'/f'{n}{pid.upper()}.pdf',bbox_inches=Bbox.from_extents(x/25.4,(H-v)/25.4,u/25.4,(H-y)/25.4))
    plt.close(fig)
def layer(fig,panel,df):
    save(df,src/f'{fig}{panel}.tsv')
def copy_plot(baseline):
    # Root position deliberately omitted. Only the endpoints and the full path enter R.
    segments=[]
    def path(u,v,x,y,group):
        rule(u,v,x,y,teal if group=='before' else slate,1.75 if group=='before' else 1.07)
        segments.append([group,u,v,x,y])
    x1,x2=26,68
    y=22
    path(x1,y,x2,y,'before')
    for x,tip in [(x1,4),(x2,90)]:
        for dy in [-6,6]:
            path(x,y,x+(tip-x)*.43,y,'after')
            path(x+(tip-x)*.43,y,x+(tip-x)*.43,y+dy,'after')
            path(x+(tip-x)*.43,y+dy,tip,y+dy,'after')
            point(tip,y+dy,slate,'o',2.4)
        point(x,y,teal,'o',4.7)
        label(x,y+4.35,'LUCA',teal,7.3,True,'center')
    for x,name in [(2,'Bacteria'),(92,'Bacteria')]:
        label(x,11.9,name,slate,7.2,False,'left' if x==2 else 'right')
        label(x,32,'Archaea',slate,7.2,False,'left' if x==2 else 'right')
    label(47,11.7,'Duplication within this edge',ochre,7.8,True,'center')
    rule(x1,16.5,x2,16.5,ochre,.75)
    for x in [x1,x2]:rule(x,16.5,x,18.3,ochre,.75)
    label(47,26,'Connecting edge E',teal,7.35,True,'center')
    label(26,32,'Copy 1',ink,7.3,False,'center')
    label(68,32,'Copy 2',ink,7.3,False,'center')
    label(99,13,'Mean divergence before LUCA',teal,8.1,True)
    label(99,18,'Half the edge between the two copies, E / 2',ink,7.6)
    label(99,25,'Divergence after LUCA',slate,8.1,True)
    label(99,30,'Mean path from each copy to its sampled tips',ink,7.6)
    if baseline:layer('1','A',pd.DataFrame(segments,columns='history x0 y0 x1 y1'.split()))
def history(alt=False,draft=False):
    paper(153)
    heading('a',1.4,4,'The molecular record of an ancient duplication')
    copy_plot(not draft)
    rule(1.5,37,178,37)
    z=selected
    if alt:
        heading('b',1.4,43,'Ancestral divergence across five protein systems')
        label(177,43,'Each row uses its predictive model',slate,7.6,False,'right')
        x=span(0,220,45,138)
        marks=[0,25,50,75,100,125,150,175,200]
        rule(x(100),51,x(100),100,ochre,.8,(0,(3,2)))
        for j,r in enumerate(z.itertuples()):
            y=55+j*10
            label(4,y,r.label,teal if j==0 else ink,8.4,j==0)
            segment(x(r.lower*100),x(r.upper*100),y,teal)
            point(x(r.R*100),y,teal,'D',4.3)
            label(177,y,f'{r.abbr}    {r.R*100:.1f}%',teal,8,True,'right')
        axis(45,138,102,x,marks,'Ancestral divergence (% of subsequent)')
        heading('c',1.4,120,'Mixture effect')
        for j,r in enumerate(z.itertuples()):
            xj=20+j*35
            a=full[full.part==r.Index].R.to_numpy()*100
            X=np.linspace(xj-11,xj+11,5)
            Y=span(0,120,141,125)
            connect(X,Y(a),teal,1.25)
            for u,v in zip(X,a):
                point(u,Y(v),teal,'o',2.9)
            label(xj,146,r.label,ink,7.4,False,'center')
        return done('1',design='linear')
    heading('b',1.4,43,'Relative divergence before LUCA')
    point(135,43,slate,'o',3.5,True)
    label(138,43,'LG',slate,7.6)
    point(148,43,teal,'D',4.1)
    label(151,43,'Selected fit',teal,7.6,True)
    # A single monotone axis spans the full range without a break.
    x=span(.35,240,41,137,True)
    for t in [1,5,10,25,50,100,200]:
        rule(x(t),51,x(t),96,ochre if t==100 else pale,.9 if t==100 else .42,(0,(2,1.8)) if t==100 else '-')
    label(x(100),49,'Equal divergence',ochre,7.1,False,'center')
    label(177,49,'Estimate  [95% range]',slate,7.3,False,'right')
    dataset=z.copy()
    dataset['LG']=full.query("model=='LG'").set_index('part').R
    for j,r in enumerate(dataset.itertuples()):
        y=55+j*9.2
        hue=teal if not j else ink
        label(3,y,r.label,hue,8.3,j==0)
        label(38.6,y,r.abbr,slate,7.25,False,'right')
        segment(x(100*r.lower),x(100*r.upper),y,teal,1.24)
        point(x(100*r.LG),y+1.48,slate,'o',3.35,True)
        point(x(100*r.R),y,teal,'D',5 if j==0 else 4.1)
        label(150.8,y,f'{100*r.R:.1f}%',hue,8.5,True,'right')
        label(177.8,y,f'[{r.lower*100:.1f}, {r.upper*100:.1f}]',slate,7.4,False,'right')
    axis(41,137,97,x,[.5,1,2,5,10,25,50,100,200],'Mean pre-LUCA distance / mean post-LUCA distance (%)',lambda f:f'{f:g}')
    rule(1.5,110.2,178,110.2)
    heading('c',1.4,116,'Relative divergence by profile model (%)')
    mx=full.pivot(index='part',columns='model',values='R').loc[list(parts)]
    delta=full[full.model=='LG+C60'].set_index('part').loc[list(parts)]
    label(178,116,'C60 − LG  (percentage points)',slate,7.5,False,'right')
    for j,r in enumerate(z.itertuples()):
        if j==0:label(41,122,'LG',slate,7.1,True,'center')
        y=127.1+j*4.95
        label(3,y,r.label,ink,7.4,j==0)
        for ind,col in enumerate(mx):
            px=41+17.8*ind
            if j==0 and ind>0:label(px,122,col[3:],slate,7.1,True,'center')
            chosen=col==r.model
            if chosen:rect(px-7.1,y-2.23,14.2,4.46,wash)
            label(px,y,f'{100*mx.loc[r.Index,col]:.1f}',teal if chosen else slate,7.6,chosen,'center')
        change=delta.loc[r.Index,'deltaR_pp']
        centre=133
        rule(centre,y-2,centre,y+2,grey,.62)
        end=centre+change*.57
        rule(centre,y,end,y,teal if change>=0 else ochre,1.48)
        point(end,y,teal if change>=0 else ochre,'o' if change>=0 else 's',2.8)
        label(177,y,f'{change:+.2f}'.replace('-','−'),teal if change>=0 else ochre,7.6,True,'right')
    if not draft:
        layer('1','B',dataset)
        layer('1','C',full)
    done('1',dict(a=(0,0,180,36),b=(0,38,180,109),c=(0,112,180,153)), 'aligned' if draft else None)
if __name__=='__main__' and 'study1' in sys.argv:
    history(True,True)
    history(False,True)
ef=selected.loc[2]
focus=grid.query("primary and originMa==4330 and lucaMa==4200").copy()
def chronology(alt=False,draft=False):
    paper(211)
    if alt:
        heading('a',1.4,4,'Required acceleration by LUCA age')
        ages=[3500,3800,4000,4100,4200,4300]
        ds=grid[(grid.originMa==4330)&grid.primary&(grid.delayMyr==0)&grid.lucaMa.isin(ages)]
        for j,(i,r) in enumerate(selected.iterrows()):
            label(3,20+j*10,r.label,ink,8.1,j==0)
            for k,l in enumerate(ages):
                u=ds[(ds.family==r.family)&(ds.lucaMa==l)].fold.item()
                if j==0:label(48+23*k,11,f'{l/1000:.2f}',slate,7.8,False,'center')
                label(48+23*k,20+j*10,f'{u:.1f}×',teal if j==0 else ink,8,j==0,'center')
        heading('b',1.4,77,'Compression at 4.20 Ga')
        for j,(i,r) in enumerate(selected.iterrows()):
            label(3,85+6*j,r.label,ink,8)
            v=focus.query('family==@r.family and windowMyr>0')
            for u in v.itertuples():
                point(55+45*np.log10(u.fold),85+6*j,ochre if u.delayMyr else teal,'o',4,open=u.delayMyr>0)
        heading('c',1.4,121,'Conditional duplication ages  ·  LUCA at 4.20 Ga')
        y=span(4200,5200,180,128)
        x=span(5,100,12,171,True)
        for j,(i,r) in enumerate(selected.iterrows()):
            a=np.geomspace(5,100,250)
            connect(x(a),y(4200+4200*r.R/a),teal if not j else slate,1.4 if not j else .85)
        for age in [4330,4360,4540]:
            rule(12,y(age),171,y(age),ochre,.55,'--')
        axis(12,171,180,x,[5,10,20,50,100],'Assumed acceleration',lambda t:f'{t}×')
        return done('2',design='matrix')
    heading('a',1.4,4,'Rates needed before LUCA')
    label(177,4,'Illustrative start  4.33 Ga     •     No delay',slate,8,False,'right')
    X=span(3500,4300,16,108)
    Y=span(.3,230,65,11,True)
    grades=[.5,1,2,5,10,20,50,100,200]
    rule(16,11,16,65,grey,.75)
    for t in grades:
        rule(14.9,Y(t),108,Y(t),pale,.5)
        label(13.6,Y(t),str(t),slate,7.5,False,'right')
    label(3.2,38,'Required acceleration (×)',ink,8,False,'center',90)
    axis(16,108,65,X,[3500,3600,3700,3800,3900,4000,4100,4200,4300],'LUCA age (Ga)',lambda t:f'{t/1000:.1f}')
    rule(X(4200),11,X(4200),65,ochre,.8,(0,(1.4,2)))
    label(115.3,13,'At 4.20 Ga',ochre,8.2,True)
    label(177.7,13,'95% range',slate,7.5,False,'right')
    curves=[]
    offsets=[20,31,38,49,56]
    for j,(i,r) in enumerate(selected.iterrows()):
        ages=np.arange(3500,4301)
        a=ages/(4330-ages)
        left=Y(a*r.R)
        curves.append(pd.DataFrame(dict(family=r.family,model=r.model,originMa=4330,lucaMa=ages,delayMyr=0,fold=a*r.R,low=a*r.lower,high=a*r.upper)))
        if j==0:
            ok=ages<=4200
            poly=np.c_[np.r_[X(ages[ok]),X(ages[ok][::-1])],np.r_[Y(a[ok]*r.lower),Y(a[ok][::-1]*r.upper)]]
            ax.add_patch(Polygon(poly,closed=True,ec='none',fc=wash))
        connect(X(ages),left,teal if j==0 else slate,1.8 if not j else 1.05,style=['-','-',(0,(3,2)),'-',(0,(2,1.7))][j],z=4 if j==0 else 3)
        tx=focus[(focus.family==r.family)&(focus.delayMyr==0)].iloc[0]
        point(X(4200),Y(tx.fold),teal if j==0 else slate,mark[i],4.3 if j==0 else 3.6,open=j>0)
        y=offsets[j]
        point(116.2,y,teal if j==0 else slate,mark[i],4.3 if j==0 else 3.6,open=j>0)
        label(119.1,y,simple[i],teal if not j else ink,7.7,j==0)
        label(151.2,y,f'{tx.fold:.1f}×',teal if not j else ink,8,True,'right')
        label(177.4,y,f'{tx.low:.1f}–{tx.high:.1f}×',slate,7.35,False,'right')
    rule(113,26,177,26)
    label(115,63,'Conditional bootstrap intervals',slate,7.35)
    rule(1.5,77.6,178,77.6)
    heading('b',1.4,83,'Time from EF duplication to LUCA')
    label(177,83,'Start 4.33 Ga    ·    LUCA 4.20 Ga',slate,8,False,'right')
    series=focus[focus.family==ef.family].sort_values('delayMyr')
    label(3,90,'Delay',slate,7.4,True)
    label(32,90,'Available interval (Myr)',slate,7.4,True)
    label(148,90,'Required rate',slate,7.4,True,'right')
    label(177,90,'95% range',slate,7.4,True,'right')
    B=span(0,130,32,124)
    for j,v in enumerate(series[series.windowMyr>0].itertuples()):
        y=96+5.45*j
        label(3,y,f'{v.delayMyr} Myr',ink,7.7)
        if v.delayMyr:
            rule(32,y,B(v.delayMyr),y,'#DAC6A1',3.6)
        rule(B(v.delayMyr),y,B(130),y,teal,3.6)
        label(126,y,f'{int(v.windowMyr)}',teal,7.65,True)
        label(148,y,f'{v.fold:.1f}×',teal,8.0,True,'right')
        label(177,y,f'{v.low:.1f}–{v.high:.1f}×',slate,7.3,False,'right')
    rule(1.5,117.3,178,117.3)
    heading('c',1.4,123,'How old would the EF duplication be?')
    label(177.6,123,'LUCA at 4.20 Ga',slate,8,False,'right')
    X2=span(5,100,17,129,True)
    Y2=span(4200,5230,178,128)
    ratespace=np.geomspace(5,100,401)
    A=ef.R*4200
    occ=4200+A/ratespace
    label(3.5,153,'Duplication age (Ga)',ink,8.0,False,'center',90)
    for t in [4200,4400,4600,4800,5000,5200]:
        label(15,Y2(t),f'{t/1000:.1f}',slate,7.3,False,'right')
        rule(16,Y2(t),17,Y2(t),grey,.6)
    rule(17,128,17,178,grey,.65)
    axis(17,129,178,X2,[5,10,20,30,50,100],'Assumed mean acceleration',lambda t:f'{t}×')
    M=[]
    for year,txt,label_y in [(4540,'Earth formation',153.7),(4360,'RNA scenario',163.1),(4330,'Illustrative start',172.8)]:
        t=A/(year-4200)
        yr=Y2(year)
        line_style='-' if year==4540 else (0,(4,2)) if year==4360 else (0,(1,1.8))
        connect([17,128,135],[yr,yr,label_y],ochre if year!=4360 else slate,.65,line_style,2)
        point(X2(t),yr,ochre if year!=4360 else slate,'o',4.6,True,7)
        rule(X2(t),yr+1,X2(t),178,pale,.7,(0,(2,2)))
        label(137,label_y-1.65,txt,ink,7.7,True)
        label(137,label_y+2.3,f'{year/1000:.2f} Ga   ·   {t:.1f}×',ochre if year!=4360 else slate,7.7,True)
        M.append([year,txt,t])
    connect(X2(ratespace),Y2(occ),teal,2.1)
    for t,dx,dy,name in [(10,10,-6.1,f'10×    {(4200+A/10)/1000:.3f} Ga'),(50,1,-14.4,f'50×    {A/50:.0f} Myr')]:
        u,v=X2(t),Y2(4200+A/t)
        point(u,v,teal,'D',4.8,True)
        rule(u+1,v-1,u+dx,v+dy,teal,.7)
        label(u+dx+1.1,v+dy-1,name,teal,7.85,True)
    
    # Directly labelled absolute-age constraints.
    label(137,131,'Mean rate',slate,7.35,True)
    label(177,131,'Duration',slate,7.35,True,'right')
    for j,t in enumerate([5,10,20]):
        label(137,135.4+4.4*j,f'{t}×',ink,7.6)
        label(177,135.4+4.4*j,f'{A/t:.0f} Myr',teal,7.7,True,'right')
    rule(1.5,190,178,190)
    heading('d',1.4,195,'Published rate contrasts')
    label(177,195,'Different protein systems and time intervals',slate,7.5,False,'right')
    indices=[0,1,2,6,4,7]
    refs=rates.iloc[indices].copy()
    refs['short']=['Buchnera','Reclinomonas','Cambrian','PsaA','IspE','ClpP1']
    refs['label']=['2.01×','2.13×','5.5×','13.2×','14×','>3,000×']
    for j,n in enumerate(refs.itertuples()):
        u=15.8+j*29.4
        label(u,201.3,n.short,ink,7.7,False,'center')
        label(u,206.5,n.label,ochre,8.2,True,'center')
        if j:rule(u-14.7,199.5,u-14.7,208.2,pale,.62)
    if not draft:
        layer('2','A',pd.concat(curves))
        layer('2','B',series)
        layer('2','C',pd.DataFrame(dict(assumedFold=ratespace,duplicationMa=occ,lucaMa=4200,requiredMyr=A/ratespace,model=ef.model,family=ef.family)))
        layer('2','Cevents',pd.DataFrame(M,columns=['ageMa','reference','assumedFold']))
        layer('2','D',refs)
    done('2',dict(a=(0,0,180,76.6),b=(0,78.3,180,116.2),c=(0,119,180,189),d=(0,191,180,211)),'curves' if draft else None)
if __name__=='__main__' and 'study2' in sys.argv:
    chronology(True,True)
    chronology(False,True)
