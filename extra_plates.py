from artwork import *
from matplotlib import ticker as ticks
def plotset(tag,layout=(2,2),w=7.09,h=4.6):
    global axes,F
    F,axes=plt.subplots(*layout,figsize=(w,h),layout='constrained',squeeze=False)
    for ax1 in axes.flat:
        ax1.spines[['top','right']].set_visible(False)
        ax1.spines[['left','bottom']].set_color(grey)
        ax1.spines[['left','bottom']].set_linewidth(.65)
        ax1.tick_params(colors=slate,labelsize=7.4,length=3,width=.6)
        ax1.set_facecolor('white')
def finish(tag,titles,files):
    for a,l,heading in zip(axes.flat,'abcdefgh',titles):
        a.set_title(l+'    '+heading,weight='bold',color=ink,loc='left',size=8.5,pad=11)
    for ext in ['pdf','png']:
        F.savefig(base/'supplementary'/f'Figure{tag}.{ext}',facecolor='white',dpi=380,pad_inches=.055,bbox_inches='tight')
    for k,frame in files.items():
        layer(tag,k,frame)
    plt.close(F)
def model_cv():
    plotset('S1',(3,2),h=6.8)
    m=panel.sort_values('part')
    v=m.pivot(index='part',columns='model',values='gainPerSite')
    fold=cv.copy()
    fold['position']=fold.model.map({m:i for i,m in enumerate(v.columns)})
    for j,i in enumerate(parts):
        a=axes.flat[j]
        d=fold[fold.part==i]
        for f,symbol in enumerate(['o','s','^']):
            fset=d[d.fold==f].sort_values('position')
            a.plot(fset.position,fset.per_site,ls=['-','--',':'][f],marker=symbol,mfc='white',ms=3.1,lw=.8,color=slate,label=f'Fold {f+1}')
        a.plot(np.arange(5),v.loc[i],'D-',color=teal,ms=3.8,lw=1.4,label='Pooled')
        a.set(xticks=range(5),xticklabels=suffix,ylim=(-.15,4.85),ylabel='Gain / site (nats)')
    gains=fold[fold.model.isin(['LG+C40','LG+C60'])].pivot(index=['part','fold'],columns='model',values='test').reset_index()
    gains['diff']=gains['LG+C60']-gains['LG+C40']
    b=axes.flat[-1]
    b.axvline(0,ls=':',color=grey,lw=.85)
    for j,i in enumerate(parts):
        for f,symbol in enumerate(['o','s','^']):
            d=gains[(gains.part==i)&(gains.fold==f)]
            b.plot(d['diff'],[4-j+(f-1)*.15],symbol,color=teal if d['diff'].item()>0 else ochre,ms=4,label=f'Fold {f+1}' if j==0 else None)
    b.set(yticks=range(5),yticklabels=list(reversed(list(simple.values()))),xlabel='C60 minus C40 (nats)',xlim=(-30,60))
    axes.flat[0].legend(loc='upper left',ncol=2,fontsize=6.5,frameon=False,columnspacing=.85,handlelength=1.6,borderpad=0)
    finish('S1',list(parts.values())+['Paired test contrasts'],dict(A=fold,F=gains))
def uncertainty():
    plotset('S4',(5,2),h=7.2)
    traces=tbl(37)
    samples=boot.merge(selected.reset_index()[['part','model']],on=['part','model'])
    original=read('EF_bootstrap_expanded')
    for j,(i,r) in enumerate(selected.iterrows()):
        subset=samples.query('part==@i')
        a,b=axes[j]
        a.hist(subset.R*100,bins=45,color=teal,lw=0,range=(0,360) if i==2 else None)
        for value in [r.lower,r.upper]:
            a.axvline(value*100,color=ochre,ls='--',lw=.95)
        a.axvline(100*r.R,color=ink,lw=1)
        a.set_ylabel('Draws' if j==2 else '',fontsize=7.4)
        if i==2:
            a.set_xlim(0,360)
            a.text(.95,.58,f'{sum(subset.R>3.60)} above 360%',transform=a.transAxes,ha='right',size=6.8,color=slate)
        a.text(.91,.8,r.abbr,transform=a.transAxes,ha='right',va='center',size=7,color=slate)
        C=traces[(traces.part==i)&(traces.model==r.model)]
        for key,col,form in [('lower',slate,'s--'),('median',teal,'o-'),('upper',ochre,'^:')]:
            b.plot(C.n,100*C[key],form,color=col,ms=3.2,lw=1.2)
        b.set_xscale('log')
        b.set_xticks([200,1000,5000,10000],['200','1k','5k','10k'])
        b.xaxis.set_minor_locator(ticks.NullLocator())
        b.set_ylim(bottom=0)
    axes[-1,0].set_xlabel('Relative divergence (%)')
    axes[-1,1].set_xlabel('Cumulative site draws')
    finish('S4',[v for name in parts.values() for v in [name,'Percentiles within model (%)']],dict(A=samples.groupby(['family','boundary']).R.agg(['size','mean','min','max']).reset_index(),B=traces))
def distance():
    plotset('S5',(2,2),h=5.8)
    p=panel.copy()
    p['half']=p.edge/2
    p['setting']=p.model.map({'LG':0,'LG+C10':1,'LG+C20':2,'LG+C40':3,'LG+C60':4})
    for a,key,unit in zip(axes.flat[:3],['half','pooled','R'],['Substitutions / site','Substitutions / site','Relative divergence (%)']):
        for j,i in enumerate(parts):
            sub=p[p.part==i].sort_values('setting')
            a.plot(sub.setting,sub[key]*(100 if key=='R' else 1),marker=mark[i],color=[teal,ochre,slate,ink,grey][j],ls=['-','-','--','-.',':'][j],lw=1.4 if j==0 else 1,ms=3.9,label=simple[i])
        a.set(xticks=range(5),xticklabels=suffix,ylabel=unit,ylim=(0,None))
    axes[0,0].legend(fontsize=7,frameon=False,loc='center',ncol=2,bbox_to_anchor=(.55,.48),handlelength=1.55)
    a=axes[1,1]
    a.axvline(0,c=slate,lw=.65)
    for j,(i,r) in enumerate(selected.iterrows()):
        a.plot([0,r.deltaR_pp],[4-j]*2,c=teal,lw=1.3)
        a.plot(r.deltaR_pp,4-j,mark[i],c=teal,ms=4.5)
        a.text(r.deltaR_pp+1.5,4-j,f'{r.deltaR_pp:+.2f}',va='center',size=7.1)
    a.set(yticks=range(5),yticklabels=list(simple.values())[::-1],ylim=(-.5,4.5),xlim=(-5,62),xlabel='Selected minus LG (percentage points)')
    finish('S5',['Mean daughter distance','Descendant reference','Distance ratio','Change after selection'],dict(ABC=p,D=selected))
def windows():
    plotset('S6',(2,2),h=5.65)
    s=grid[(grid.family==ef.family)&(grid.model=='C60')]
    scenarios=s[s.delayMyr==0]
    for origin in [4200,4330,4360,4400,4540]:
        d=scenarios[scenarios.originMa==origin].sort_values('lucaMa')
        axes[0,0].semilogy(d.lucaMa/1000,d.fold,lw=1.15,marker='.',ms=2.6,label=f'{origin/1000:.2f}',color={4200:grey,4330:teal,4360:slate,4400:ochre,4540:ink}[origin])
    axes[0,0].legend(title='Start (Ga)',fontsize=7,title_fontsize=7,frameon=False,ncol=2)
    for d,col in zip([0,25,50,100,200],[teal,slate,ochre,grey,ink]):
        v=s[(s.originMa==4330)&(s.delayMyr==d)]
        axes[0,1].semilogy(v.lucaMa/1000,v.fold,'.-',ms=3,color=col,label=str(d))
    axes[0,1].legend(title='Delay (Myr)',fontsize=7,title_fontsize=7,frameon=False,ncol=2)
    for a in axes[0]:
        a.set_xlabel('LUCA age (Ga)')
        a.set_ylabel('Relative rate')
    srcB=grid.query('family==@ef.family and originMa==4330 and lucaMa==4200 and windowMyr>0 and interval!="unavailable"')
    for (m,d),col in zip(srcB.groupby('model',sort=False),[slate,ochre,grey,ink,teal]):
        d=d.sort_values('delayMyr')
        axes[1,0].plot(d.delayMyr,d.fold,'.-',ms=4,lw=1.2,color=col,label=m.split('+')[-1])
    axes[1,0].legend(fontsize=7,ncol=2,frameon=False)
    axes[1,0].set(xlabel='Delay (Myr)',ylabel='Relative rate')
    lines=inverse.query("primary and lucaMa==4200")
    for j,i in enumerate(parts):
        r=selected.loc[i]
        d=lines[lines.family==r.family]
        axes[1,1].loglog(d.assumedFold,d.requiredMyr,marker=mark[i],ms=3.4,color=[teal,ochre,slate,ink,grey][j],lw=1.35 if j==0 else .9,ls=['-','-','--','-.',':'][j],label=simple[i])
    axes[1,1].set(xlabel='Assumed rate multiplier',ylabel='Required time (Myr)')
    axes[1,1].legend(fontsize=6.8,frameon=False)
    finish('S6',['EF across starting assumptions','EF at 4.33 Ga','EF models with LUCA at 4.20 Ga','Family durations at 4.20 Ga'],dict(A=scenarios,B=s[s.originMa==4330],C=srcB,D=lines))
def alternatives():
    plotset('S7',(2,2),h=5.6)
    efmore=read('EF_additional')
    q=tbl(39)
    a=axes[0,0]
    lo=min(q.R.min(),q.R_restricted.min())*.97
    hi=max(q.R.max(),q.R_restricted.max())*1.02
    a.plot([lo,hi],[lo,hi],ls='--',color=slate,lw=.9)
    a.plot(q.R_restricted,q.R,'o',ms=4.3,c=teal)
    a.set(xlim=(lo,hi),ylim=(lo,hi),xlabel='Two fitted lengths (R)',ylabel='All parameters refitted (R)')
    b=axes[0,1]
    for j,m in enumerate(['core_sites','core_blocks','free_tree']):
        g=efmore[efmore.scenario==m].rho
        b.hlines(j,*g.quantile([.025,.975]),color=slate,lw=1.45)
        b.plot(g.median(),j,'D',color=teal,ms=4.3)
    b.set(yticks=[0,1,2],yticklabels=['Core sites','Core blocks','Search tree'],ylim=(-.5,2.5),xlabel='LG ratio')
    c=axes[1,0]
    st=read('EF_structure_fits').query('subset.str.startswith("drop_bin")')
    c.plot([1,2,3,4,5,6],100*st.rho,'o-',color=teal)
    c.axhline(full.query("part==2 and model=='LG'").R.item()*100,color=slate,ls=':')
    c.set(xlabel='Omitted sixth of EF alignment',ylabel='LG divergence (%)',ylim=(0,100))
    d=axes[1,1]
    eq=selected.reset_index()
    for j,v in enumerate(eq.itertuples()):
        d.plot([100*v.R,100*v.equalCopy],[4-j,4-j],color=slate)
        d.plot(100*v.equalCopy,4-j,'o',color=ochre,mfc='white',ms=6)
        d.plot(100*v.R,4-j,'D',color=teal,ms=3.5)
    d.set(xscale='log',yticks=range(5),yticklabels=list(simple.values())[::-1],ylim=(-.5,4.5),xlabel='Divergence (%)',xticks=[8,20,50,100])
    d.xaxis.set_major_formatter(ticks.ScalarFormatter())
    d.xaxis.set_minor_locator(ticks.NullLocator())
    finish('S7',['EF pilot with identical site draws','Within-copy sensitivity','Column deletion','Equal versus pooled weighting'],dict(A=q,B=efmore,C=st,D=eq))
def retained():
    # Figure S2 retains the historical LG trees. S3a retains the distinct fixed, search and filter arms.
    panelrows=read('refits').pivot(index='part',columns='arm',values='R')
    plotset('S3',(1,2),h=3)
    l,r=axes[0]
    for x,sym,c in zip(['LG','LG+C20','pairs','occupied','nni'],['o','s','+','x','^'],[slate,teal,ochre,ink,grey]):
        l.scatter(panelrows[x],range(5),s=25,marker=sym,label=x,color=c)
    l.set_yticks(range(5),['ATP','EF','Leu / Val','SRP','Tyr / Trp'])
    l.set(xlabel='Relative distance',xlim=(0,1.09),ylim=(-.5,4.5))
    l.legend(frameon=False,fontsize=7,ncol=2)
    EF=read('EF_structure_fits').iloc[[0,1,2,3,18,19,20]].copy()
    EF['description']=['Original','GTPase','Structural core','Strict core','MAFFT 50%','MAFFT 80%','Core C20']
    r.hlines(range(len(EF)),0,EF.rho,color=pale)
    r.scatter(EF.rho,list(range(len(EF))),color=teal,s=20)
    r.set(yticks=range(len(EF)),yticklabels=EF.description,xlabel='Relative distance')
    finish('S3',['Taxon filters and local searches','EF structural and alignment checks'],dict(A=panelrows.reset_index(),B=EF))
if __name__=='__main__':
    model_cv()
    retained()
    uncertainty()
    distance()
    windows()
    alternatives()
