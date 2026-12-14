"""Page geometry in millimetres, with y measured from the top."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.font_manager import findfont,FontProperties
import math
mpl.rcParams.update({'font.family':'Liberation Sans','font.size':8,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'HC1','axes.unicode_minus':True})
findfont(FontProperties(family='Liberation Sans'),fallback_to_default=False)
ink='#202D34';slate='#536872';teal='#106D70';blue='#335F9C';ochre='#99621C';grey='#82939B';pale='#D8E1E3';mist='#EEF3F3'
def scale(a,b,c,d,log=False):
    fn=math.log if log else float
    return lambda v:c+(d-c)*(fn(v)-fn(a))/(fn(b)-fn(a))
def canvas(height):
    global ax,fig
    fig=plt.figure(figsize=(183/25.4,height/25.4),dpi=150)
    ax=fig.add_axes([0,0,1,1],xlim=(0,183),ylim=(height,0))
    ax.axis('off')
def text(x,y,s,size=8,color=ink,bold=False,ha='left',rotation=0):
    return ax.text(x,y,s,ha=ha,va='center',fontsize=size,color=color,weight='bold' if bold else 'normal',rotation=rotation,zorder=9)
def panel(x,y,s):text(x,y,s,11,ink,True)
def line(x,y,u,v,col=slate,w=.65,ls='-',z=1):
    ax.plot([x,u],[y,v],lw=w,color=col,ls=ls,zorder=z,solid_capstyle='butt')
def path(x,y,col,w,ls,z=2):ax.plot(x,y,color=col,lw=w,ls=ls,zorder=z)
def rect(x,y,w,h,col):ax.add_patch(Rectangle((x,y),w,h,color=col,lw=0,zorder=0))
def dot(x,y,col,shape='o',ms=5,open=False):
    ax.plot(x,y,marker=shape,ms=ms,mec=col,mfc='white' if open else col,mew=1.05,ls='none',zorder=6)
def axis(x1,x2,y,fn,ticks,label,fmt=str):
    line(x1,y,x2,y)
    for t in ticks:
        u=fn(t);line(u,y,u,y+1.1)
        text(u,y+3.6,fmt(t),7.7,slate,ha='center')
    text((x1+x2)/2,y+8.6,label,8.7,ha='center')
def save(n):
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    for t in ax.texts:
        b=t.get_window_extent(renderer)
        assert b.x0>0 and b.y0>0 and b.x1<fig.bbox.x1 and b.y1<fig.bbox.y1,t.get_text()
    for ext in ['pdf','svg','png']:fig.savefig(f'build/figure{n}.{ext}',dpi=600,facecolor='white')
    plt.close(fig)
