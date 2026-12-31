"""Data figures. The source views are orthographic projections of reloaded wall triangles."""
from aggregate import *
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np
from pathlib import Path
import sys
import theme as style
ink,teal,blue,orange,pale,slate,gold=style.ink,style.sage,style.navy,style.brick,style.grid,style.slate,style.ochre
style.style()
out=Path('rendered')
def publish(f,no):
    out.mkdir(exist_ok=True,parents=True)
    f.savefig(out/style.filename(no),bbox_inches='tight',pad_inches=.04,dpi=600,metadata={'CreationDate':None})
    plt.close(f)
def title(ax,txt):
    ax.set_title(txt,loc='center',pad=5)
def guide(f,y,lo=.01,hi=.99,c=ink,width=.8):
    f.add_artist(Line2D([lo,hi],[y,y],transform=f.transFigure,color=c,lw=width))
def txt(f,x,y,s,**kw):
    kw.setdefault('ha','center');kw.setdefault('va','center')
    return f.text(x,y,s,**kw)
tags=['legacy','current']
names=[display[m] for m in cr_methods]
walls=lines('wall_mesh.jsonl')
ref=js(E/'wall_reference.json')
def wm(m,t):return first(walls,method=m,tag=t)
def ass(r,k=25):return r['assignment'][str(k)]
def strip_models(f,bottom,ht):
    for j,t in enumerate(['reference']+tags):
        ax=f.add_axes([.332*j+.006,bottom,.323,ht]);ax.axis('off')
        ax.imshow(plt.imread(E/('plate_'+t+'.png')),interpolation='lanczos')
def hero():
    f=plt.figure(figsize=(6.65,2.86))
    strip_models(f,.255,.628)
    for j,(title0,t) in enumerate(zip(['Reference IFC','Earlier merger','Current merger'],['reference']+tags)):
        x=(j+.5)/3
        txt(f,x,.94,'('+chr(97+j)+')  '+title0,weight='bold',fontsize=11)
        if j:
            row=wm('Original',t);a=ass(row)
            desc='%d walls   ·   %d matched'%(len(row['spans']),a['tp'])
            note='Summed span  %.2f m'%sum(r['oriented'] for r in row['spans'])
        else:
            desc='%d reference walls'%len(ref['spans'])
            note='Summed span  %.2f m'%sum(r['oriented'] for r in ref['spans'])
        txt(f,x,.21,desc,fontsize=10.1,weight='bold')
        txt(f,x,.143,note,fontsize=9.5)
    guide(f,.895,c=slate,width=.6);guide(f,.098,c=slate,width=.55)
    f.legend(handles=[Patch(fc=c,label=t)for c,t in zip(['#98acb8','#308c97','#d88150'],['Reference','Matched prediction','Unmatched prediction'])],ncol=3,loc='lower center',bbox_to_anchor=(.5,-.024),fontsize=9.5,handlelength=1.3,handleheight=.75)
    publish(f,1)
def bars(ax,x,y,width,c,hatch,name):
    ax.bar(x,y,width,fc=c,ec=ink,lw=.43,hatch=hatch,label=name,zorder=2)
def storage_figure():
    f=plt.figure(figsize=(7.07,4.85),layout='constrained')
    grid=f.add_gridspec(2,6,height_ratios=[1,1.08],hspace=.09)
    a,b,c=[f.add_subplot(grid[0,i:i+2])for i in [0,2,4]]
    x=np.arange(5)
    bars(a,x,gaps,.62,blue,'..','Hybrid')
    a.set_xticks(x,['170','171','180','C','D'])
    a.axhline(0,c=ink,lw=.75);a.set(ylim=(-1,1),xlabel='Room or apartment',ylabel='Size difference (%)')
    h=[(slate,'', 'o:'),(style.plum,'','D-'),(blue,'..','s--')]
    for i,(k,l,(col,pattern,line)) in enumerate(zip(stnames,stshort,h)):
        bars(b,np.arange(2)+.246*(i-1),[means(k,z,20)for z in [comp,plan]],.239,col,pattern,l)
        c.plot([10,20,50,100],[means(k,comp,z) for z in [10,20,50,100]],line,color=col,ms=4,lw=1.25,label=l,markerfacecolor='white' if i==0 else col,zorder=4-i)
    b.set_xticks([0,1],['Complex','Planar'])
    b.set(ylabel='Mean F1 (%)',ylim=(0,50));b.legend(loc='upper center',ncol=2,fontsize=7.4,columnspacing=.82,handlelength=1.08)
    c.set(xticks=[10,20,50,100],xlabel='Tolerance (mm)',ylabel='Complex F1 (%)',ylim=(0,100),xlim=(4,105))
    c.legend(loc='lower right',fontsize=7.5,handlelength=1.35)
    for axis,name in [(a,'(a) Hybrid vs direct'),(b,'(b) Coverage at 20 mm'),(c,'(c) Tolerance sweep')]:
        title(axis,name);axis.grid(axis='both' if axis==c else 'y')
    for n,(typ,label) in enumerate([(comp,'(d) Complex components'),(plan,'(e) Planar surfaces')]):
        a=f.add_subplot(grid[1,:3] if n==0 else grid[1,3:])
        rows=filt(storage,group_type=typ,codec=standard)
        labs=[i['scene'].replace('Apartment','').replace('S','')+' '+i['ifc_class'][3:].lower() for i in rows]
        x=np.arange(len(rows))
        for i,(k,l,c,hatch) in enumerate([(standard,'Direct',style.plum,''),(hybrid,'Hybrid',blue,'..')]):
            y=[float(first(storage,codec=k,scene=r['scene'],ifc_class=r['ifc_class'])['f1_20mm'])for r in rows]
            bars(a,x+(.18 if i else -.18),y,.355,c,hatch,l)
        a.set_xticks(x,labs,rotation=43,ha='right',rotation_mode='anchor',fontsize=7.8)
        a.tick_params(axis='x',pad=4)
        a.set(ylabel='F1 at 20 mm (%)',ylim=(0,60 if n==0 else 100))
        title(a,label);a.grid(axis='y');a.legend(loc='upper right',ncol=2,handlelength=1.25)
    publish(f,5)
def sweep():
    f,axes=plt.subplots(1,3,figsize=(7.02,2.6),layout='constrained')
    for a,field,cap,top in zip(axes[:2],[mainf,f50],['(a) Complex F1 at 20 mm','(b) Complex F1 at 50 mm'],[31,67]):
        for k,l,c,d in [('Standard_GPCC_TMC13','Direct',style.plum,'D-'),('MultiScale_RD_MCAQ_GPCC','RD',blue,'o-'),('Uniform_Resample_GPCC','Uniform',gold,'s--')]:
            rows=filt(mb,codec=k);el=[filt(rows,target_bpp=q) for q in sorted(set(z['target_bpp'] for z in rows),key=float)]
            a.plot([avg(g,'actual_bpp') for g in el],[avg(g,field) for g in el],d,label=l,color=c,ms=3.8,lw=1.25)
        a.set(xlabel='Bits per input point',ylabel='Complex F1 (%)',ylim=(0,top),xticks=[.5,1,2,3,4])
        a.legend(loc='lower right',fontsize=7.6);a.grid(axis='both');title(a,cap)
    a=axes[-1]
    for i,l in enumerate(scene[:3]):
        c=[blue,teal,orange][i]
        for r in filt(pairs,scene=l):
            a.scatter(float(r['d2_proxy_mm']),float(r['f20_pp']),s=22,marker='os^'[i],fc=c if r in eligible else 'white',ec=c,zorder=3)
    a.axvline(0,c=ink,lw=.8);a.axhline(0,c=ink,lw=.8);a.grid(axis='both')
    a.set(xlabel='Δ directional RMSE (mm)',ylabel='Δ F1 at 20 mm (pp)',ylim=(-26,6),xticks=[-4,-3,-2,-1,0,1])
    a.legend(handles=[Line2D([],[],marker=k,color=c,label=l,ls='',ms=4)for k,c,l in zip('os^',[blue,teal,orange],scene[:3])],ncol=3,loc='upper center',fontsize=7.5,columnspacing=.56,handlelength=.65)
    title(a,'(c) RD minus direct')
    publish(f,8)
def oriented(r):
    return sum(s['oriented'] for s in r['spans'])
def span_error(r):return 100*abs(oriented(r)/oriented(ref)-1)
def changes():
    f,axes=plt.subplots(1,3,figsize=(7.07,2.88),layout='constrained')
    x=np.arange(5)
    import sensitivity
    sens=sensitivity.stats()
    panel=read(E/'surface_panel.csv')
    names=['Input','Random','Fast','Light','A-MCAQ']
    for i,(a,title0) in enumerate(zip(axes,['(a) Surface F1','(b) Wall instance F1','(c) Oriented span error'])):
        for j,(c,h) in enumerate([(blue,''),(teal,'///')]):
            vals=[]
            for m in cr_methods:
                e,r=[wm(m,t)for t in tags]
                def delta(k):return cr(m)[k]-cr(m,'legacy')[k]
                vals.append([[delta('obs_f1_50mm'),delta('obs_f1_100mm')],[delta('wall_f1_pct'),ass(r)['f1']-ass(e)['f1']],[span_error(e),span_error(r)]][i][j])
            if i==0:
                mm=[50,100][j]
                points=[first(sens,method=m,mm=mm) for m in cr_methods]
                xx=x+(j-.5)*.33
                for k,row in enumerate(points):
                    a.plot([xx[k]]*2,[row['lo'],row['hi']],lw=1.25,color=c,zorder=3)
                    for q in ['lo','hi']:
                        a.plot(xx[k],row[q],marker='_',color=c,ms=5.5,mew=1.05,zorder=3)
                def control(m,t):
                    return float(first(panel,method=m,tag=t,mm=str(mm),seed='42')['f1'])
                y=[control(m,'current')-control(m,'legacy') for m in cr_methods]
                assert min([r['lo'] for r in points]+y)>-3.5 and max([r['hi'] for r in points]+y)<4.5
                a.plot(xx,y,ls='',marker=['o','s'][j],ms=4.9,mew=1.1,mfc=c if not j else 'white',mec=c,label=str(mm)+' mm',zorder=5)
            else:
                bars(a,x+(j-.5)*.36,vals,.355,c,h,[['50 mm','100 mm'],['Centre','Mesh'],['Earlier','Current']][i][j])
        title(a,title0)
        a.set_xticks(x,names,rotation=31,ha='right',rotation_mode='anchor')
        a.tick_params(axis='x',pad=5)
        a.set(ylabel='Change in F1 (pp)' if i<2 else 'Absolute error (%)',ylim=[(-3.5,5.35),(-14,5.7),(0,108)][i])
        a.axhline(0,c=ink,lw=.78);a.grid(axis='y')
        a.legend(loc='upper center',ncol=2,columnspacing=.72,handlelength=1.22,fontsize=7.9)
    publish(f,17)
def mismatch():
    from collections import Counter
    r=wm('Original','current');a=ass(r)
    cand=[(i,j,w)for i,j,w in r['positive_overlaps'] if w>=25]
    tally=Counter(i for i,j,w in cand)
    idx=max(tally,key=tally.get)
    missed=max((s['oriented'],i)for i,s in enumerate(ref['spans']) if not tally[i])[1]
    pairs=dict(a['pairs']);accepted=set(pairs.values())
    f=plt.figure(figsize=(6.62,3.28))
    pl=f.add_axes([.01,.077,.372,.8]);pl.axis('off');pl.set_aspect('equal')
    for i,s in enumerate(ref['spans']):
        hi=i in [idx,missed]
        x,y=np.array(s['ends']).T
        pl.plot(x,y,lw=2.45 if hi else 1.55,c=teal if i==idx else orange if i==missed else '#96a7b0',solid_capstyle='butt')
    pl.text(9.5,21.25,'A',weight='bold',color=teal)
    pl.text(-1.32,10,'B',weight='bold',color=orange)
    pl.plot([.4,5.4],[-5.15,-5.15],marker='|',lw=1.2,c=ink)
    pl.text(6.25,-5.15,'5 m',va='center',fontsize=8.7)
    txt(f,.005,.956,'(a)  Reference walls',ha='left',weight='bold',fontsize=10.5)
    txt(f,.401,.956,'(b)  A     Three eligible predictions',ha='left',weight='bold',fontsize=10.5)
    p=f.add_axes([.52,.438,.46,.398])
    seg=np.array(ref['spans'][idx]['ends']);seg=seg[np.argsort(seg[:,0])]
    u=seg[1]-seg[0];length=np.linalg.norm(u);u/=length
    p.set(ylim=(3.49,-.47),xlim=(-.4,length+.4),xticks=[0,5,10,15],xlabel='Position along reference wall (m)')
    p.spines['left'].set_visible(True);p.grid(axis='x');p.tick_params(axis='y',length=0)
    p.plot([0,length],[0,0],lw=3,c=slate,solid_capstyle='butt')
    labs=['Reference']
    for y,(i,j,s) in enumerate([v for v in cand if v[0]==idx],1):
        x=np.sort((np.array(r['spans'][j]['ends'])-seg[0])@u)
        win=pairs[i]==j
        p.plot(x,[y]*2,c=teal if win else orange,lw=3,ls='-' if win else '--',solid_capstyle='butt')
        p.text(x[0]-.56 if x[0]>9 else x[1]+.56,y,'%.1f%%'%s,va='center',ha='right' if x[0]>9 else 'left',fontsize=9.3)
        labs.append(('Match ' if win else 'Other ')+str(y))
    p.set_yticks(range(4),labs)
    guide(f,.212,.405,.99,pale,1.2)
    txt(f,.404,.153,'(c)  B     No eligible prediction',ha='left',weight='bold',fontsize=10.5)
    best=max([v for i,j,v in r['positive_overlaps'] if i==missed]+[0.])
    txt(f,.404,.06,f"Span {ref['spans'][missed]['oriented']:.2f} m     Best overlap {best:.1f}%     Cutoff 25%",ha='left',fontsize=9.45)
    publish(f,21)
def draw_all(folder):
    global out
    out=folder
    hero();storage_figure();sweep();changes();mismatch();linked()

def linked():
    import extension as ex
    f=plt.figure(figsize=(6.6,3.28))
    ax=f.add_axes([.255,.16,.564,.704])
    ax.spines['left'].set_visible(True)
    y=np.array([0,1,2.34,3.34,4.68,5.68,6.68]);rows=['Complex points, 20 mm','Complex points, 50 mm','IFC surface, 50 mm','IFC surface, 100 mm','Wall overlap, 10%','Wall overlap, 25%','Wall overlap, 50%']
    ax.set(yticks=y,yticklabels=rows,xlim=(-4.0,4.0),ylim=(7.24,-.56),xticks=range(-4,5))
    ax.tick_params(axis='y',length=0,pad=5,labelsize=9.3);ax.axvline(0,c=ink,lw=1.05)
    ax.axhline(4.01,color='#b5c4cb',lw=.7)
    ax.axhline(1.67,color='#b5c4cb',lw=.7)
    ax.set_xlabel('RD-MCAQ minus bisection in F1 (percentage points)')
    vals=[]
    for m in ex.new:
        c=first(ex.cloud,method=m)
        e=[ex.get(ex.models,m,k) for k in tags]
        vals.append([[c[mainf]]*2,[c[f50]]*2]+[[r[k] for r in e]for k in ['obs_f1_50mm','obs_f1_100mm']]+[[200*ass(wm(m,t),k)['tp']/(61+len(wm(m,t)['spans'])) for t in tags] for k in [10,25,50]])
    delta=np.array(vals[1])-np.array(vals[0])
    def height(z):return .864-.704*(z+.56)/7.8
    def colour(x):return blue if x>0 else orange
    for i,(z,(x,w)) in enumerate(zip(y,delta)):
        ax.axhline(z,color=pale,ls="--",lw=.48,zorder=-1)
        if i<2:
            ax.scatter(x,z,marker='D',s=35,c=colour(x),zorder=5)
            txt(f,.922,height(z),f'{x:+.2f}',color=colour(x),weight='bold')
        else:
            ax.plot([x,w],[z-.115,z+.115],lw=1.3,c='#6E7781',zorder=2)
            ax.scatter(x,z-.115,marker='o',s=37,c=colour(x),zorder=5)
            ax.scatter(w,z+.115,marker='s',s=36,ec=colour(w),fc='white',lw=1.45,zorder=5)
            for xc,el in zip([.884,.965],[x,w]):
                txt(f,xc,height(z),f'{el:+.2f}',fontsize=9,color=colour(el),weight='bold')
    f.legend(handles=[Line2D([],[],marker=k,color=ink,mfc='white' if k=='s' else ink,ls='',label=t,ms=5.4) for k,t in zip('Dos',['Before reconstruction','Earlier (E)','Current (C)'])],ncol=3,loc='upper center',bbox_to_anchor=(.421,1.012),handlelength=1.0,handletextpad=.32,columnspacing=1.55)
    for xc,el in zip([.884,.965],'EC'):txt(f,xc,.942,el,fontsize=9.6,weight='bold')
    publish(f,22)
if __name__=='__main__':draw_all(Path(sys.argv[1]))
