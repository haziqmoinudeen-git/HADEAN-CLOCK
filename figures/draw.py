from frozen import *
from style import *
def temporal():
    canvas(132)
    panel(2,4,'a');panel(77,4,'b')
    a=counts[0]
    text(9,4,'Cross-braced ages',9,ink,True)
    for x,v,label in [(11,a['nodes'],'Internal nodes'),(37,a['mirrors'],'Mirrors'),(62,a['classes'],'Distinct ages')]:
        text(x+2,13,v,13,ink,True,'center')
        text(x+2,18,label,7.6,slate,ha='center')
    for x,s in [(26,'−'),(51,'=')]:text(x,13,s,13,slate,ha='center')
    for i,r in enumerate(counts):
        y=28+17*i
        text(5,y,'LUCA calibration '+('retained' if i else 'withdrawn'),8.1,ink,True)
        if i:text(71,y,'0 scaling',8.1,teal,True,'right')
        else:
            text(67.8,y,'V(T) ~ C T',8.7,teal,True,'right')
            text(67.9,y-1.25,str(m),7.6,teal,True)
        w=66/a['classes']
        rect(5,y+3,w,6,ink)
        rect(5+w,y+3,r['closure']*w,6,pale)
        text(5+w*(1+r['closure']/2),y+6,str(r['closure'])+' bounded',7.6,ink,ha='center')
        if r['m']:
            rect(71-w*m,y+3,w*m,6,teal)
            text(71-w*m/2,y+6,f'{m} scaling',7.8,'white',True,'center')
    rect(5,58.8,.65,2.4,ink)
    text(7,60,'1 root in each bar',7.8,slate)
    text(71,60,'Bounded = calibrated closure',7.6,slate,ha='right')
    text(84,4,'Root priors without direct LUCA calibration',9,ink,True)
    text(84,9,'Prior only  ·  Other calibrations retained',7.8,slate)
    for x,label,c,mark,hollow in [(85,'Nominal',grey,'o',True),(111,'Scale prediction',ochre,'D',True),(146,'Sampled (95%)',teal,'o',False)]:
        dot(x,15,c,mark,4.3,hollow);text(x+3,15,label,7.8)
    X=scale(2,450,106,178,True)
    for i,r in enumerate(priors):
        y=22.4+i*6.8
        text(103,y,r['distribution'],8,ha='right')
        left,mid,right=[X(float(r[k])) for k in ['obs025','obs50','obs975']]
        line(X(r['nominal']),y,mid,y,pale,1.15)
        dot(X(r['nominal']),y,grey,'o',4.5,True)
        dot(X(float(r['q50'])),y-1.23,ochre,'D',3.35,True)
        line(left,y+1,right,y+1,teal,1.1)
        for u in (left,right):line(u,y+.25,u,y+1.75,teal,.7)
        dot(mid,y+1,teal,'o',3.5)
        if i==2:text(left-2,y-1.55,f"{float(r['obs50']):.2f} Ga",7.7,teal,True,'right')
    axis(106,178,54,X,[2,5,10,20,50,100,200,400],'Root age (Ga)')
    panel(2,71,'c')
    text(9,71,'Deposited LUCA ages',9,ink,True)
    text(179,71,f'Prior probability of LUCA older than 4.0 Ga   {prob:.4%}',8.7,teal,True,'right')
    X=scale(3.98,4.54,40,144)
    for x,label,c,mark,o in [(43,'Effective prior',slate,'o',True),(75,'Posterior',teal,'s',False)]:
        dot(x,79,c,mark,4.6,o);text(x+3,79,label)
    text(108,79,'Mean and 95% interval',7.8,slate)
    text(168,79,'Shift (Myr)',7.8,slate,True,'center')
    line(X(4),83,X(4),120,grey,.75,(0,(2,2)))
    for i,r in enumerate(updates):
        y=87.5+i*9.1
        if i%2==0:text(3,y+4.55,['Concatenated','Partitioned'][i//2],7.8,ink,True)
        text(37,y,r['clock'],7.8,ha='right')
        for key,dy,c,marker in [('prior',-1.55,slate,'o'),('posterior',1.55,teal,'s')]:
            l,u,v=[X(float(r[key+'_'+k])) for k in ('q025','mean','q975')]
            line(l,y+dy,v,y+dy,c,1.1)
            for x in (l,v):line(x,y+dy-.8,x,y+dy+.8,c,.8)
            dot(u,y+dy,c,marker,4.6 if key=='prior' else 3.8,key=='prior')
        text(168,y,f"−{r['younger_Myr']:.1f}",8.3,teal,True,'center')
    line(3,101.15,179,101.15,pale,.55)
    axis(40,144,120,X,[4,4.1,4.2,4.3,4.4,4.5],'LUCA age (Ga)',lambda v:f'{v:.1f}')
    save(1)
colors=[slate,blue,ochre,teal]
styles=[(0,(3,2)),(0,(5,2,1,2)),(0,(1,1.4)),'-']
def molecular():
    canvas(164)
    panel(2,4,'a');panel(79,4,'b')
    text(9,4,'Universal paralogues',9,ink,True)
    text(86,4,'Elongation factors',9,ink,True)
    X=scale(0,80,31,68)
    names={'EF_Tu_G':'EF-Tu / EF-G','ATP_synthase':'ATP synthase','SRP_SR':'SRP / receptor','TyrRS_TrpRS':'TyrRS / TrpRS','LeuRS_ValRS':'LeuRS / ValRS'}
    for i,r in enumerate(families):
        y=11.3+6.65*i;v=float(r['rho'])*100
        c=teal if i==0 else slate
        text(28.5,y,names[r['family']],7.8,c,i==0,'right')
        line(31,y,X(v),y,teal if not i else '#B8C6CB',1.55)
        dot(X(v),y,c,'D' if not i else 'o',4.6)
        text(X(v)+2.5,y,f'{v:.1f}%',7.7,c,i==0)
    axis(31,68,43,X,[0,20,40,60,80],'Ancestral depth (%)')
    A=scale(40,125,94,125);B=scale(0,800,139,170)
    line(A(100),9,A(100),43,grey,.7,(0,(2,2)))
    for i,r in enumerate(scores):
        y=12+8.6*i;c=colors[i];v=float(r['rho'])*100
        text(90.5,y,r['fit'],8,c,i==3,'right')
        if i==0:
            for k in ['p025','p975']:
                u=A(100*float(r[k]));line(u,y-.9,u,y+.9,c,.8)
                line(u,y,A(v),y,c,1.1)
        dot(A(v),y,c,['o','s','^','D'][i],4.5)
        text(134,y,f'{v:.1f}',7.7,c,i==3,'right')
        line(B(0),y,B(r['gain']),y,c,1.2)
        dot(B(r['gain']),y,c,['o','s','^','D'][i],4.5)
        text(181,y,(f"{r['gain']:.1f}" if i else '0'),7.7,c,i==3,'right')
    axis(94,125,43,A,[40,60,80,100,120],'Ancestral depth (%)')
    axis(139,170,43,B,[0,200,400,600,800],'Held-out log-likelihood gain')
    panel(2,61,'c')
    text(9,61,'Conditional duplication age',9,ink,True)
    text(53,61,'LUCA at 4.2 Ga',8.1,slate)
    for i,f in enumerate(fits):
        x=98+21*i
        line(x,61,x+8,61,colors[i],1.4,styles[i]);text(x+10,61,f,8,colors[i],i==3)
    X=scale(5,100,18,129,True);Y=scale(4.2,5.2,112,68)
    for t in [4.2,4.4,4.6,4.8,5,5.2]:
        y=Y(t);line(17,y,18,y);text(15.7,y,f'{t:.1f}',7.8,slate,ha='right')
    text(4,90,'Duplication age (Ga)',8.6,ha='center',rotation=90)
    line(18,68,18,112)
    for i,(k,label) in enumerate([('CAI','Solar System solids'),('Earth','Earth formation'),('habitability','Habitability scenario'),('RNA','RNA optimum scenario')]):
        t=float(targets[k]['benchmark_Ga']);y=Y(t);yy=[90,95,102,107][i]
        col=grey if i<2 else '#957849'
        ls='-' if i<2 else (0,(3,2))
        line(18,y,129,y,col,.7,ls);line(129,y,133,yy,col,.7);line(133,yy,135,yy,col,.7)
        text(136,yy,label,7.6,ink);text(181,yy,str(t) if i==0 else f'{t:.2f}',7.6,ink,False,'right')
    for i,f in enumerate(fits):
        data=[r for r in curves if r['fit']==f]
        path([X(r['fold_post']) for r in data],[Y(r['age_Ga']) for r in data],colors[i],1.65 if i==3 else 1.2,styles[i],i+2)
    u=X(10);v=Y(comparison[0]['age10_Ga'])
    line(u,v,u,112,teal,.7,(0,(1,2)))
    dot(u,v,teal,'o',5,True);line(u+.6,v-1,53,76,teal)
    text(54,75,f"10×   {comparison[0]['age10_Ga']:.3f} Ga",8,teal,True)
    for i,k in enumerate(['Earth','RNA']):
        f=float(targets[k]['fold_post']);u=X(f);v=Y(float(targets[k]['benchmark_Ga']))
        dot(u,v,teal,'o',5,True)
        line(u+.6,v-1,u+7,v-12.5,teal)
        text(u+8,v-13,f'{f:.1f}×',8,teal,True)
    axis(18,129,112,X,[5,10,20,30,50,100],'Ancestral rate / mean post-LUCA rate',lambda v:f'{v}×')
    panel(2,130,'d');text(9,130,'C60   ·   Rates required over 130 Myr (4.33 to 4.20 Ga)',9,ink,True)
    text(178,130,'Age at 10×',7.9,slate,True,'right')
    X=scale(.15,20,50,153,True)
    for i,r in enumerate(comparison):
        y=137.5+i*8
        text(3,y,['Mean post-LUCA rate','Descendant upper endpoint'][i],8)
        l=X(r['rate']);u=X(required)
        line(l,y,u,y,pale,1.55)
        dot(l,y,slate,['o','s'][i],4.8,True);dot(u,y,teal,'D',4.7)
        text(l+3,y-1.95,f"{r['rate']:.3f}",7.7,slate)
        text(105,y-1.95,f"{r['fold']:.1f}×",8.4,teal,True,'center')
        text(u-3,y-1.95,f'{required:.3f}',7.7,teal,True,'right')
        text(178,y,f"{r['age10_Ga']:.3f} Ga",8,ink,False,'right')
    axis(50,153,151,X,[.2,.5,1,2,5,10,20],'Amino acid substitutions per site per Gyr')
    save(2)
if __name__=='__main__':
    temporal()
    molecular()
