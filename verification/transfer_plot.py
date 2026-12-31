"""ISPRS change in observed and unrestricted F1, relative span error and wall assignment."""
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import theme as t, transfer
def build(folder):
    z=transfer.load()
    t.style()
    fig,axes=plt.subplots(1,3,figsize=(7.65,2.92),gridspec_kw={'width_ratios':[1.25,1,1.07]})
    fig.subplots_adjust(left=.105,right=.988,bottom=.205,top=.842,wspace=.155)
    titles=['(a) Surface F1, 100 mm','(b) Absolute span error','(c) Wall instance F1']
    for k,ax in enumerate(axes):
        ax.set_title(titles[k],fontsize=10.2,pad=7)
        ax.set_ylim(5.52,-.52)
        ax.set_yticks(range(6),transfer.labels if k==0 else ['']*6)
        ax.tick_params(axis='y',length=0,pad=5)
        ax.grid(axis='x',lw=.5)
        ax.axvline(0,c=t.ink,lw=.86,zorder=1)
        ax.xaxis.set_major_locator(MaxNLocator(5,min_n_ticks=3,steps=[1,2,2.5,5,10]))
        for j in range(1,6):ax.axhline(j-.5,color=t.grid,ls=':',lw=.44,zorder=0)
        ax.margins(x=.135)
    a,b,c=axes
    for j,r in enumerate(z):
        a.plot([r['lomodel100'],r['himodel100']],[j-.106]*2,color=t.navy,lw=1.25,marker='|',ms=4.7,mew=.9)
        a.plot(r['dmodel100'],j-.106,'o',ms=4.6,c=t.navy)
        a.plot(r['dmodel100_all'],j+.136,'o',ms=4.2,c=t.navy,mfc='white',mew=1.)
        b.plot([0,r['derr']],[j,j],lw=1.65,color=t.brick)
        b.plot(r['derr'],j,'s',ms=4.7,c=t.brick)
        for kk,(cut,marker,clr) in enumerate([(10,'^',t.slate),(25,'o',t.sage),(50,'v',t.plum)]):
            c.plot(r['dw'+str(cut)],j+(kk-1)*.207,marker=marker,ms=4.85 if kk==1 else 4.35,
                   mec=clr,mfc=clr if kk==1 else 'white',mew=.96,ls='none')
    for j,r in enumerate(z):
        x=r['derr']
        if x>0.7*max(q['derr'] for q in z):
            b.annotate(f'{x:.1f}',(x,j),xytext=(-3,5),textcoords='offset points',fontsize=7.5,ha='right',color=t.brick)
    def legend(ax,items):
        ax.legend(handles=[Line2D([],[],ls='none',marker=m,ms=4.6,mec=cl,mfc=fill,label=n) for n,m,cl,fill in items],
                  loc='lower center',bbox_to_anchor=(.5,1.115),ncol=len(items),fontsize=8.4,handlelength=.85,handletextpad=.32,columnspacing=.9,borderaxespad=0)
    legend(a,[('Observed','o',t.navy,t.navy),('All reference','o',t.navy,'white')])
    legend(c,[('10%','^',t.slate,'white'),('25%','o',t.sage,t.sage),('50%','v',t.plum,'white')])
    b.text(.5,1.163,'Lower is better',ha='center',va='center',transform=b.transAxes,fontsize=8.6,style='italic')
    fig.text(.55,.037,'Current minus earlier (percentage points)',ha='center',fontsize=9.6)
    folder.mkdir(exist_ok=True,parents=True)
    fig.savefig(folder/'F17.pdf',bbox_inches='tight',pad_inches=.045,metadata={'CreationDate':None})
    plt.close(fig)
if __name__=='__main__':build(Path(sys.argv[1]))
