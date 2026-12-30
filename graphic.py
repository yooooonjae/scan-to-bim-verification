"""Graphical abstract from the two full-input IFC projections and Tables 6 and 7."""
from pathlib import Path
import sys
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import theme
import aggregate as a
import extension as ex
import sensitivity

def build(folder):
    theme.style()
    folder.mkdir(exist_ok=True,parents=True)
    f=plt.figure(figsize=(8.0,3.45))
    def txt(x,y,s,**kw):
        kw.setdefault('ha','center')
        return f.text(x,y,s,va='center',**kw)
    txt(.5,.943,'How well does surface agreement reflect wall reconstruction?',fontsize=15,weight='bold')
    f.add_artist(Line2D([.015,.985],[.893,.893],transform=f.transFigure,color=theme.ink,lw=.75))
    for i,t in enumerate(ex.tags):
        x=.151+.281*i
        ax=f.add_axes([x-.137,.250,.274,.534]);ax.axis('off')
        ax.imshow(plt.imread(a.E/('plate_'+t+'.png')),interpolation='lanczos')
        w=ex.get(ex.mesh,'Original',t)
        txt(x,.815,('Earlier merger','Current merger')[i],weight='bold',fontsize=11.8)
        txt(x,.222,f"{len(w['spans'])} walls, {ex.match(w)['tp']} matched",weight='bold',fontsize=10.7)
        u=sensitivity.split(w)
        txt(x,.158,f"Unmatched span  {u['unassigned_m']:.2f} m",fontsize=10.1)
    f.legend(handles=[Patch(fc=c,label=l)for c,l in [('#308c97','Matched wall'),('#d88150','Unmatched wall')]],loc='center',bbox_to_anchor=(.289,.089),ncol=2,fontsize=9.7,handlelength=1.22)
    ax=f.add_axes([.633,.244,.343,.514])
    y=np.arange(2)
    for i,t in enumerate(ex.tags):
        v=[a.cr('Original',t)['obs_f1_100mm'],ex.err(ex.get(ex.mesh,'Original',t))]
        ax.bar(y+(.355*i-.1775),v,width=.351,fc=[theme.navy,theme.sage][i],ec=theme.ink,lw=.52,hatch=['','///'][i],label=['Earlier','Current'][i])
        for k,z in enumerate(v):ax.text(k+.355*i-.1775,z+1.6,f'{z:.2f}',ha='center',va='bottom',fontsize=9.6)
    ax.grid(axis='y')
    ax.legend(ncol=2,loc='lower center',bbox_to_anchor=(.5,1.03),fontsize=9.7,handlelength=1.3,handletextpad=.4)
    ax.set(ylim=(0,92),yticks=range(0,81,20),ylabel='Percent',xticks=y,xticklabels=['Surface F1\nat 100 mm','Oriented span\nerror'])
    ax.tick_params(labelsize=9.8)
    txt(.5,.043,'CRAS Lab   ·   25 mm input   ·   61 reference walls   ·   25% mesh overlap   ·   Surface sampling seed 42',fontsize=9.1)
    import transfer
    sites=transfer.load()
    count=sum(sites[j]['dmodel100']*sites[j]['derr']>0 for j in transfer.primary)
    f.add_artist(Line2D([.015,.985],[.008,.008],transform=f.transFigure,color=theme.ink,lw=.55))
    import compare
    cs=[r for r in compare.changes(compare.records()) if r['volume']=='m1' and r['contrast']=='C-E' and r['site']!='TUB2']
    n=sum(r['model']>0 and r['error']>0 for r in cs)
    txt(.5,-.042,f'ISPRS   |   Higher surface F1 and larger span error in {count}/5 buildings with observed recall and {n}/5 in shared cells.',fontsize=10.12,weight='bold')
    for ext in ['pdf','png']:
        f.savefig(folder/('graphical_abstract.'+ext),dpi=560,bbox_inches='tight',pad_inches=.058,**({'metadata':{'CreationDate':None}} if ext=='pdf' else {}))
    plt.close(f)
if __name__=='__main__':build(Path(sys.argv[1]) if len(sys.argv)>1 else Path('rendered'))
