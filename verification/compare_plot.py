"""Paired effects on shared and full extents. No geometry or site imagery."""
import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import theme as t,compare as c
def build(folder):
    t.style()
    values=c.lookup(c.records())
    fig,axes=plt.subplots(1,3,figsize=(7.65,3.14),gridspec_kw={'width_ratios':[1,1,1.3]})
    fig.subplots_adjust(left=.112,right=.982,bottom=.174,top=.775,wspace=.13)
    cases=[('model','E','(a) Model surface F1',[-2,0,2,4,6,8,10],(-2,11.1)),
           ('wall','B','(b) Wall surface F1',[0,15,30,45,60],(-4.5,62)),
           ('error','B','(c) Absolute span error',[-100,0,100,200,300,400],(-115,492))]
    for j,(ax,(m,other,title,ticks,lim)) in enumerate(zip(axes,cases)):
        ax.set_title(title,fontsize=10.1,pad=6)
        ax.set(yticks=range(6),yticklabels=[c.show(s) for s in c.names] if not j else ['']*6,
               xticks=ticks,xlim=lim,ylim=(5.5,-.5))
        ax.tick_params(axis='y',length=0,pad=5)
        ax.tick_params(axis='x',labelsize=8.25)
        ax.grid(axis='x')
        ax.axvline(0,c=t.ink,lw=.82)
        for y,s in enumerate(c.names):
            if y:ax.axhline(y-.5,ls=':',color=t.grid,lw=.52,zorder=0)
            x=[values[s,k,'C'][m]-values[s,k,other][m] for k in ['full','m1']]
            ax.plot(x,[y-.12,y+.12],color=t.slate,lw=.86,zorder=2)
            ax.plot(x[0],y-.12,'o',ms=4.8,mfc='white',mec=t.navy,mew=1.08,zorder=3)
            ax.plot(x[1],y+.12,'s',ms=4.55,color=t.brick,zorder=3)
            if j==2 and s=='UVigo':
                ax.text(x[0]-10,y-.21,f'{x[0]:.0f}',fontsize=7.8,color=t.navy,ha='right')
        ax.set_xlabel('C minus '+other+' (pp)',labelpad=3)
    fig.legend(handles=[Line2D([],[],ls='none',marker=ma,mfc=fc,mec=ec,ms=5,mew=1.05,label=label)
              for ma,fc,ec,label in [('o','white',t.navy,'Full extent'),('s',t.brick,t.brick,'Shared 1 m cells')]],
              ncol=2,loc='upper center',bbox_to_anchor=(.54,1.015),fontsize=9.65,handlelength=1,columnspacing=2.4)
    folder.mkdir(exist_ok=True,parents=True)
    fig.savefig(folder/'F18.pdf',bbox_inches='tight',pad_inches=.047,metadata={'CreationDate':None})
    plt.close(fig)
if __name__=='__main__':build(Path(sys.argv[1]))
