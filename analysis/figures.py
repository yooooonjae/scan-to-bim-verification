"""Build the data plots and, when available, the model projections."""
from pathlib import Path
import sys,csv
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle


root=Path(__file__).resolve().parent
folder=Path(sys.argv[1])
folder.mkdir(parents=True,exist_ok=True)
font='STIXGeneral'
navy='#151515'
deep='#1f4872'
teal='#204f79'
ice='#c8e1e5'
gold='#d16a29'
russet='#8c530b'
mist='#dadada'
line='#c3d0d6'
gray='#373737'
white='#ffffff'
mpl.rcParams.update({'pdf.fonttype':42,'font.family':font,'font.size':11.5,'axes.linewidth':.55,
 'axes.spines.top':True,'axes.spines.right':True,'xtick.direction':'out','ytick.direction':'out',
 'axes.labelcolor':navy,'text.color':navy,'xtick.color':gray,'ytick.color':gray,
 'lines.solid_capstyle':'round','hatch.linewidth':.65})
def records(name):
    with (root/'results'/(name+'.csv')).open() as fd:return list(csv.DictReader(fd))
def page(height):
    global f,a,H
    H=height
    f=plt.figure(figsize=(6.5,H/72))
    a=f.add_axes([0,0,1,1],xlim=(0,468),ylim=(H,0))
    a.axis('off')
def save(i):
    f.savefig(folder/('Fig'+str(i)+'.pdf'),dpi=600,metadata={'Title':'Fig. '+str(i),'CreationDate':None,'Creator':'Matplotlib'})
    plt.close(f)
def txt(x,y,s,size=11.5,b=False,ha='left',c=navy,**kwargs):
    a.text(x,y,s,va='center',ha=ha,fontweight='bold' if b else 'normal',fontsize=size,color=c,zorder=8,**kwargs)
def seg(x,y,X,Y,c=line,w=.75,style='-',z=2):
    a.plot([x,X],[y,Y],color=c,lw=w,ls=style,zorder=z)
def box(x,y,w,h,color,ec='none',lw=.6,hatch=None,z=3):
    a.add_patch(Rectangle((x,y),w,h,facecolor=color,edgecolor=ec,lw=lw,hatch=hatch,zorder=z))
# The base case follows the same plans as the review example in the text.
# A and B are separated only to show the two coincident objects.
page(298)
for x,title in [(0,'(a)  Reference (8 m)'),(240,'(b)  Reconstruction (8 m)')]:
    txt(x+114,9,title,12,True,'center')
    for y in (48,93):
        if x==0:
            box(x+47,y-4,120,8,'#cfdae1',navy,.85)
            txt(x+177,y,'4 m',11)
        elif y==48:
            box(x+47,y-10,120,8,teal,navy,.7)
            box(x+47,y+2,120,8,'#e6b855',navy,.7,hatch='///')
            txt(x+40,y-6,'A',11,True,'right');txt(x+40,y+6,'B',11,True,'right')
            txt(x+177,y-6,'4 m',11);txt(x+177,y+6,'4 m',11)
        else:
            a.add_patch(Rectangle((x+47,y-4),120,8,fc='none',ec=gray,ls=(0,(4,2.7)),lw=.8))
            txt(x+107,y-15,'Missing',11,False,'center')
txt(117,126,'(c)  Allocation to the copies',12,True,'center')
txt(358,126,'(d)  With an unmatched wall C (3 m)',12,True,'center')
for j in [0,1]:
    ax=f.add_axes([(35+240*j)/468,44/H,186/468,112/H])
    ax.set_ylim(-.20,4.45)
    ax.set_yticks(range(5))
    ax.grid(axis='y',c=mist,ls=':',lw=.6)
    ax.tick_params(labelsize=10.8,length=3,width=.65)
    ax.set_axisbelow(True)
    if not j:
        ax.set_xlim(-.18,4.18)
        ax.set_xticks(range(5))
        ax.plot([0,4],[4,0],c=teal,lw=1.6,marker='o',ms=4)
        ax.plot([0,4],[0,4],c=russet,lw=1.6,ls='--',marker='s',ms=4)
        ax.plot([0,4],[4,4],c=gray,lw=1.15,ls='-.')
        ax.text(2,4,'A + B',fontsize=10.6,ha='center',va='center',bbox=dict(pad=1.8,fc=white,ec='none'))
        ax.text(.97,2.48,'A',ha='center',va='center',fontsize=11.5,weight='bold',color=teal)
        ax.text(3.03,2.48,'B',ha='center',va='center',fontsize=11.5,weight='bold',color=russet)
        ax.set_xlabel('Credit to A (m)',labelpad=4)
        ax.set_ylabel('Excess (m)',labelpad=5)
    else:
        ax.set_xlim(-.5,5.5)
        ax.set_xticks(range(6),['A','B','C','A, C','B, C','A, B'])
        ax.axvline(2.5,c=gray,ls=':',lw=.7)
        for k,val in enumerate([0,0,3,3,3,4]):
            best=k in [2,5]
            ax.vlines(k,0,val,color=teal if best else gray,lw=1.15)
            ax.plot(k,val,marker='o' if best else 's',ms=6,mfc=teal if best else white,mec=teal if best else gray)
        ax.set_xlabel('Selected walls',labelpad=4)
        ax.set_ylabel('Minimum excess (m)',labelpad=5)
save(1)

# Orthographic, registered IFC projections. Both detail windows use the
# same magnification, including the wall occluded by other faces.
def view(name,x,y,w,h):
    im=plt.imread(root/'views'/(name+'.png'))
    a.imshow(im,extent=[x,x+w,y+h,y],aspect='auto',interpolation='none',zorder=0)
def ruler(x,y,w,lab):
    seg(x,y,x+w,y,navy,1.7)
    for X in (x,x+w):seg(X,y-2.3,X,y+2.3,navy,.85)
    txt(x+w+5,y,lab,10.7)
if all((root/'views'/(name+'.png')).is_file() for name in ['cloud', 'ref', 'original', 'joint', 'original_detail', 'joint_detail']):
    cras=next(r for r in records('additional') if (r['site'],r['model'])==('CRAS','C'))
    assert (int(cras['one_changed']),int(cras['k']))==(1,6)
    page(475)
    for j,(name,title) in enumerate([('cloud','(a)  Scan below 1.35 m'),('ref','(b)  Reference (61 walls)'),
                  ('original','(c)  Original ranking'),('joint','(d)  Joint selection')]):
        x=240*(j%2)
        y=176*(j//2)
        w,h=228,228*.79
        txt(x+114,y+9,title,12,True,'center')
        sy=y-1
        view(name,x,sy,w,h)
        if j<2:
            ruler(x+5,sy+164,w/32.4*5,'5 m')
        else:
            cx,cy=(.530,.480) if j==2 else (.886,.545)
            zoom=2.75
            W,D=204,77
            dx,dy=W/(w*zoom),D/(h*zoom)
            x0,y0=min(.977-dx,cx-dx/2),cy-dy/2
            X,Y=x+w*x0,sy+h*y0
            box(X,Y,w*dx,h*dy,'none',white,2.3,z=3)
            box(X,Y,w*dx,h*dy,'none',navy,.85,z=4)
            for i in [0,1]:
                seg(X+i*w*dx,Y+h*dy,x+12+i*W,356,white,1.6,z=2)
                seg(X+i*w*dx,Y+h*dy,x+12+i*W,356,gray,.56,z=3)
            view(name+'_detail',x+12,356,W,D)
            box(x+12,356,W,D,'none',navy,.65)
            minimum=int(cras['one' if j==2 else 'joint'])/1000
            txt(x+114,445,f'Minimum excess = {minimum:.3f} m',11.5,False,'center')
    for x,col,lab in [(38,'#256b84','Shared (5)'),(177,'#ee772c','Exchanged (1)'),(319,'#c4d3da','Unselected (51)')]:
        box(x,460,15,9,col,gray,.45);txt(x+21,465,lab,11)
    save(2)
else:
    print('Fig. 2 skipped. Local projections are required. See README.md.')

# Use the same projection for the two walls in a site, and one common scale
# for both residual axes. The endpoints in each row are complementary.
if all((root/'views'/(name+'.png')).is_file() for name in ['GM_A', 'GM_B', 'UVigo_A', 'UVigo_B']):
    pairs=records('pairs')
    page(293)
    for j,(A,B,tag,title,what) in enumerate(zip(pairs[::2],pairs[1::2],['GM','UVigo'],
            ['(a)  Grainger Museum, reference vs. P','(b)  University of Vigo, candidate C'],['Deficit','Excess'])):
        y=9+143*j
        lo=int(A['lower']);hi=int(A['upper']);total=int(A['group_mm'])
        assert total-hi==int(B['lower']) and total-lo==int(B['upper']) and hi-lo==int(B['shared'])
        txt(3,y,title,12,True)
        txt(465,y,f'{what} of pair = {total/1000:.3f} m',11.5,False,'right')
        seg(3,y+11,465,y+11,gray,.6)
        for m,r in enumerate([A,B]):
            x=4+104*m
            view(tag+'_'+r['code'],x+(27 if j==0 and m else 24 if j==1 and m else 0),y+22,101,60.6)
            txt(x+50,y+97,'Wall '+r['code'],11.5,True,'center')
        ax=f.add_axes([253/468,(H-y-91)/H,201/468,69/H])
        ax.set_xlim(-.3,8.35)
        ax.set_xticks(range(0,9,2))
        ax.set_ylim(-.5,1.66)
        ax.set_yticks([1,0],['A','B'])
        ax.tick_params(labelsize=11,length=2.5,width=.65)
        ax.grid(axis='x',lw=.65,ls=':',color=line)
        ax.set_xlabel(what+' (m)',labelpad=2,fontsize=11)
        for m,r in enumerate([A,B]):
            c=teal if m==0 else russet
            l,u=int(r['lower'])/1000,int(r['upper'])/1000
            ax.plot([l,u],[1-m,1-m],c=c,lw=1.75,marker='o' if m==0 else 's',ms=5,mec=c,mfc=c if m==0 else white)
            ax.text((l+u)/2,1.15-m,f'{l:.3f}–{u:.3f}',ha='center',va='bottom',fontsize=10.5)
    save(3)
else:
    print('Fig. 3 skipped. Local projections are required. See README.md.')
# Counts across thresholds. Show missed/total and percentage for four reported
# cutoffs, then link those cutoffs and the secondary peak on the 1 mm profile.
data=records('profile')
t=np.array([int(d['tau']) for d in data])
exact=np.array([int(d['possible'])-int(d['always']) for d in data])
observed=np.array([int(d['sample_max_count'])-int(d['sample_min_count']) for d in data])
delta=exact-observed
assert (delta>=0).all() and np.array_equal(t,np.arange(3001))

page(367)
txt(234,8,'(a)  Walls with allocation-dependent decisions',12,True,'center')
box(4,29,16,10,teal,ec=navy,lw=.6)
txt(25,34,'Detected in 22 orders',10.8)
box(176,29,16,10,'#e2b64a',ec=russet,lw=.65,hatch='///')
txt(197,34,'Missed',10.8)
txt(464,34,'Missed / total (%)',10.6,True,'right',gray)

cutoffs=[0,100,500,1000]
for j,i in enumerate(cutoffs):
    y=60+j*28
    txt(64,y,format(i,',')+' mm',10.8,False,'right',gray)
    w=1.88
    box(74,y-9,observed[i]*w,18,teal,ec=navy,lw=.55)
    box(74+observed[i]*w,y-9,delta[i]*w,18,'#e2b64a',ec=russet,lw=.65,hatch='///')
    pct=100.0*delta[i]/exact[i]
    txt(464,y,f'{delta[i]} / {exact[i]} ({pct:.1f}%)',10.8,True,'right',navy)


txt(234,178,'(b)  Missed decisions at 1 mm intervals',12,True,'center')

ax=f.add_axes([45/468,43/H,416/468,131/H])
ax.set_xlim(-0.05,3.04);ax.set_ylim(0,31.5)
ax.set_yticks([0,10,20,30])
ax.set_xticks(np.arange(0,3.1,.5))
ax.set_xticklabels(['0','0.5','1','1.5','2','2.5','3'])
ax.set_xlabel('Review threshold (m)',labelpad=6,fontsize=11.0)
ax.tick_params(labelsize=10.5,length=3,pad=4,color=gray)
ax.set_axisbelow(True)
ax.grid(axis='y',lw=.58,c=mist)
ax.set_ylabel('Walls missed',fontsize=11.0)
ax.spines['bottom'].set_color(gray)

ax.fill_between(t/1000,0,delta,step='post',color='#efcc75',alpha=.48,zorder=2)
ax.step(t/1000,delta,where='post',color='#805710',lw=1.0,zorder=3)

# Mark the four cutoffs from (a) and the secondary peak in [0.5, 1.0] m
for i in cutoffs:
    tx=i/1000
    ax.plot([tx,tx],[0,delta[i]],color=gray,lw=.85,ls=':',zorder=4)
ax.scatter([i/1000 for i in cutoffs],[delta[i] for i in cutoffs],
           s=38,facecolors=teal,edgecolors=white,linewidths=1.1,clip_on=False,zorder=6)

peak_i=int(np.argmax(delta[500:1001])+500)
peak_v=int(delta[peak_i])
ax.plot([peak_i/1000,peak_i/1000],[0,peak_v],color=gray,lw=.85,ls=':',zorder=4)
ax.scatter(peak_i/1000,peak_v,s=44,marker='D',facecolors=white,edgecolors=navy,linewidths=1.4,zorder=6)

ann_kw=dict(va='center',ha='left',fontsize=10.5,
            arrowprops=dict(arrowstyle='-',color=gray,lw=.8,shrinkA=2,shrinkB=4))
ax.annotate(f'0 mm: {delta[0]}',xy=(0.0,delta[0]),xytext=(0.24,27.8),
            color=navy,**ann_kw)
ax.annotate(f'100 mm: {delta[100]}',xy=(0.1,delta[100]),xytext=(0.36,21.4),
            color=navy,**ann_kw)
ax.annotate(f'500 mm: {delta[500]}',xy=(0.5,delta[500]),xytext=(0.44,14.8),
            color=gray,**ann_kw)
ax.annotate(f'{peak_i} mm: {peak_v}',xy=(peak_i/1000,peak_v),xytext=(1.28,22.2),
            color=navy,**ann_kw)
ax.annotate(f'1,000 mm: {delta[1000]}',xy=(1.0,delta[1000]),xytext=(1.28,12.4),
            color=gray,**ann_kw)
save(4)

# Unified trade-off scatter across both baselines (budget = 10%, excluding TUB2).
# Zero differences (13 and 18 ties) are counted in the key.
B=[v for v in records('budgets') if v['budget']=='ten' and v['site']!='TUB2']
def comp(key):
    subset={(u['site'],u['model']):u for u in B if u['rule']==key}
    assert len(subset)==20
    return subset
J=comp('joint')

groups={}
for key,n in [('one',7),('lower',2)]:
    D=comp(key)
    changed=[]
    for tag,u in J.items():
        v=D[tag]
        dl=(int(u['floor'])-int(v['floor']))/1000
        da=float(u['surface_100'])-float(v['surface_100'])
        if dl or da:changed.append((tag,dl,da))
    assert len(changed)==n
    changed.sort(key=lambda q:-q[1])
    groups[key]=changed

page(320)
a.scatter(16,10,s=45,marker='o',facecolors=teal,edgecolors=navy,linewidths=.8,zorder=8)
txt(29,10,'Original ranking (7 changes, 13 ties)',11.2)
a.scatter(236,10,s=42,marker='D',facecolors=white,edgecolors=russet,linewidths=1.5,zorder=8)
txt(249,10,'Individual minima (2 changes, 18 ties)',11.2)

ax=f.add_axes([50/468,44/H,410/468,249/H])
ax.set_xlim(-1.4,22.8);ax.set_ylim(-58,152)
ax.set_xticks([0,5,10,15,20])
ax.set_yticks([-50,0,50,100,150])
ax.set_yticklabels(['−50','0','50','100','150'])
ax.set_xlabel('Change in minimum excess (m)',labelpad=6,fontsize=11.0)
ax.set_ylabel('Change in area beyond 100 mm (m²)',labelpad=6,fontsize=11.0)
ax.tick_params(labelsize=10.5,length=3,pad=4,color=gray)
ax.set_axisbelow(True)
ax.grid(True,lw=.5,c=mist)
ax.spines['left'].set_color(gray)
ax.spines['bottom'].set_color(gray)

ax.axhline(0,color=gray,lw=.85,ls='--',zorder=2)
ax.axvline(0,color=gray,lw=.7,ls=':',zorder=1)
# Direct annotation of all nonzero differences.
for key,mk,fc,ec,lw,sz in [('one','o',teal,navy,.7,44),('lower','D',white,russet,1.5,45)]:
    for tag,dl,da in groups[key]:
        ax.scatter(dl,da,s=sz,marker=mk,facecolors=fc,edgecolors=ec,linewidths=lw,zorder=6)

offsets={
    ('one',('UoM','E')):(9.4,133.0,'left',False),
    ('one',('TUB1','E')):(6.7,94.0,'left',False),
    ('one',('UoM','C')):(12.6,58.6,'left',False),
    ('one',('GM','C')):(7.3,50.5,'center',True),
    ('one',('Fire-Brigade','C')):(10.6,25.8,'left',False),
    ('one',('TUB1','P')):(4.3,10.2,'right',False),
    ('lower',('GM','C')):(0.9,44.5,'left',True),
}
for key in ('one','lower'):
    for tag,dl,da in groups[key]:
        site,model=tag
        lab=f"{site.replace('-',' ')} {model}"
        if tag==('UVigo','C'):
            txt_s=f"{lab}\n{dl:+.3f} m, {format(da,'+.1f').replace('-','−')} m²"
            if key=='one':
                ax.annotate(txt_s,xy=(dl,da),xytext=(12.5,-16),ha='right',va='center',fontsize=10.8)
            else:
                ax.annotate(txt_s,xy=(dl,da),xytext=(18,-41.4),ha='right',va='center',fontsize=10.8)
        else:
            tx,ty,ha,use_line=offsets[(key,tag)]
            if use_line:
                ax.annotate(lab,xy=(dl,da),xytext=(tx,ty),ha=ha,va='center',
                            fontsize=10.9,color=navy,
                            arrowprops=dict(arrowstyle='-',color=gray,lw=.75,shrinkA=2,shrinkB=5))
            else:
                ax.text(tx,ty,lab,ha=ha,va='center',fontsize=10.9,color=navy,zorder=7)
save(5)

# Ten common objects and the four different walls of each 14-object list.
# Report list minima. The sum of individual minima is a different quantity.
if all((root/'views'/(name+'.png')).is_file() for name in ['vigo_joint', 'vigo_rank', 'vigo_member1', 'vigo_member2', 'vigo_member3', 'vigo_member4', 'vigo_member5']):
    page(385)
    V={r['rule']:r for r in records('budgets') if (r['site'],r['model'],r['budget'])==('UVigo','C','ten')}
    for j,(rule,name,title) in enumerate([('lower','rank','(a)  Individual minima'),('joint','joint','(b)  Joint selection')]):
        x=j*238
        txt(x+115,9,title,12,True,'center')
        view('vigo_'+name,x,20,230,184)
        r=V[rule]
        assert int(r['k'])==14 and int(r['n'])==134
        txt(x+115,217,f"Minimum excess = {int(r['floor'])/1000:.3f} m",11.5,False,'center')
        txt(x+115,232,f"Distant area = {float(r['surface_100']):.1f} m²",11.5,False,'center')
    for x,col,lab in [(39,'#256782','Shared (10)'),(174,'#f47e25','List-specific (4)'),(316,'#dfebef','Unselected (120)')]:
        box(x,247,15,9,col,gray,.45);txt(x+22,252,lab,11)
    txt(234,277,'(c)  Five selected walls competing for credit from one reference wall',12,True,'center')
    five=records('vigo_group')
    assert len(five)==5 and all(int(r['reference_count'])==1 for r in five)
    for i,r in enumerate(five):
        x=78+i*78
        view(f'vigo_member{i+1}',x,292,74,74*.44)
        txt(x+37,336,r['role'].capitalize(),11,True,'center')
        for h,k in enumerate(['span_mm','lower_mm']):
            txt(x+37,356+h*17,format(int(r[k])/1000,'.3f'),11.2,False,'center')
    seg(2,345,466,345,gray,.5)
    txt(2,356,'Span (m)',11.2)
    txt(2,373,'Minimum (m)',11.2)
    save(6)
else:
    print('Fig. 6 skipped. Local projections are required. See README.md.')
