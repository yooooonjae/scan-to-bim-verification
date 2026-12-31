"""Build orthographic illustrations of the pair and budget examples from the archived IFC files."""
import sys,csv
from pathlib import Path
import numpy as np
from scipy import ndimage as nd
from matplotlib import image as mi
from axes import read_axes,bins
from intervals import compare
from budget import network,plan,rank,minimum
from mesh_check import walls
from cras_views import Camera
from verify import read

def camera(t,width,aspect,azimuth,elevation,fill=.94):
    c=Camera(width);c.H=round(width*aspect)
    az,el=np.deg2rad([azimuth,elevation])
    ca,sa,ce,se=np.cos(az),np.sin(az),np.cos(el),np.sin(el)
    c.right=np.array([-sa,ca,0.])
    c.down=np.array([se*ca,se*sa,-ce])
    c.eye=np.array([ce*ca,ce*sa,se])
    M=np.stack([c.right,c.down,c.eye])
    m=t.reshape(-1,3)@M.T
    c.center=(m.max(0)+m.min(0))/2@M
    c.scale=fill*min(np.array([c.W,c.H])/np.ptp(m[:,:2],axis=0))
    return c

def surface(cam,t,i,color):
    sc=cam.walls(t,i)
    pic=cam.paint(sc,[color])
    return sc[1],pic
def blend(cam,base,t,i,chosen,color,weight=1):
    use=np.isin(i,chosen)
    mask,layer=surface(cam,t[use],i[use],color)
    base[mask]=np.rint(base[mask]*(1-weight)+weight*layer[mask]).astype('uint8')
    return mask
def vigo(t,i,s,x,y,out,width,az,el):
    cam=camera(t,width,.8,az,el,.985)
    mask,bg=surface(cam,t,i,(211,220,224))
    bg=np.rint(bg*.47+255*.53).astype('uint8')
    blend(cam,bg,t,i,s,(37,103,130),.94)
    for name,k in [('rank',x),('joint',y)]:
        pic=bg.copy()
        group=blend(cam,pic,t,i,k,(244,126,37))
        outline=nd.maximum_filter(group,size=max(3,round(width*.002)))&~group
        pic[outline]=[87,43,15]
        mi.imsave(out/f'vigo_{name}.png',pic)
def mesh(path,axes):
    tri=[];ids=[]
    for k,(gid,p) in enumerate(walls(path)):
        assert gid==axes[k].gid
        tri.append(p);ids.extend([k]*len(p))
    return np.vstack(tri),np.asarray(ids)
def pairpic(t,i,ab,ax,tag,out,width):
    # A local elevation aligned with A. Use consistent projected horizontal and vertical scales.
    a,b=ab
    vec=ax[a].direction.copy()
    if vec[1]<0:vec=-vec
    theta=np.rad2deg(np.arctan2(-vec[0],vec[1]))
    sel=np.isin(i,ab)
    cam=camera(t[sel],width,.6,theta+17,19,.93)
    # Separate projections preserve the true relative scale, footprint and camera.
    for name,k,color in [('A',a,(41,124,141)),('B',b,(250,148,66))]:
        ok=i==k
        mask,im=surface(cam,t[ok],i[ok],color)
        mi.imsave(out/f'{tag}_{name}.png',im)
    print(tag,'axes and projection verified',len(ab))
def make(base,patch,out,width=2420):
    out.mkdir(exist_ok=True,parents=True)
    expected={(r['site'],r['model']):r['sha256'] for r in read('field_inputs')}
    for site,key,side,shift in [('GM','P','ref',2608),('UVigo','C','pred',7177)]:
        ref=base/site/'ref.ifc'
        pred=(base if site=='UVigo' else patch)/site/(key+'.ifc')
        a,ea,ha=read_axes(ref);b,eb,hb=read_axes(pred)
        assert not ea and not eb and expected[site,'R']==ha and expected[site,key]==hb
        _,d,r=compare(a,b)
        X,Y,rows,path=(a,b,d,ref) if site=='GM' else (b,a,r,pred)
        t,i=mesh(path,X)
        match=[j for j,z in enumerate(rows) if z['size']==2 and z['shared']==shift]
        assert len(match)==2
        for k,v in zip(match,[q for q in read('pairs') if q['site']==site]):
            assert all(v[s]==rows[k][s] for s in ['lower','upper','shared','group_mm'])
        pairpic(t,i,match,X,site,out,width//2)
        if site=='GM':continue
        g=network(b,a)
        f,J=plan(g,r,14)[0][14]
        L=rank([z['lower'] for z in r],14)
        S,x,y=sorted(set(J)&set(L)),sorted(set(L)-set(J)),sorted(set(J)-set(L))
        assert (len(S),len(x),len(y),f,minimum(g,L),minimum(g,S))==(10,4,4,193179,174368,138288)
        assert len({r[k]['group'] for k in y})==1 and r[y[0]]['size']==22
        assert len({r[k]['group'] for k in x})==4
        assert [b[k].length for k in y]==[14595,17033,16209,15276]
        assert sum(r[k]['lower'] for k in J)==154848
        print('UVigo C, four exchanged, joint list minimum',f,'vs',minimum(g,L),'common ten',minimum(g,S))
        vigo(t,i,S,x,y,out,width,210,55)
        # Isolate the part of the joint list within this competition group.
        kept=[k for k in S if r[k]['group']==r[y[0]]['group']]
        five=kept+y
        assert len(kept)==1 and len(five)==5
        _,_,idx,src,dst=g
        partners=set(bins(a,100)[5][dst[np.isin(idx[src],five)]])
        assert len(partners)==1
        span=sum(b[k].length for k in five)
        floor=minimum(g,five)
        assert (span,sum(r[k]['lower'] for k in five),floor)==(80216,29487,67818)
        assert f-sum(r[k]['lower'] for k in J)==floor-sum(r[k]['lower'] for k in five)
        print('UVigo C, five walls, span',span,'max credit',span-floor,'minimum',floor)
        sel=np.isin(i,five)
        cam=camera(t[sel],1220,.44,12,21,.97)
        with (out/'vigo_group.csv').open('w',newline='') as fd:
            wr=csv.writer(fd,lineterminator='\n')
            wr.writerow(['role','span_mm','lower_mm','five_floor_mm','five_credit_mm','reference_count'])
            for m,k in enumerate(five):
                use=i==k
                _,im=surface(cam,t[use],i[use],(37,103,130) if not m else (250,142,59))
                mi.imsave(out/f'vigo_member{m+1}.png',im)
                wr.writerow(['retained' if not m else 'added',b[k].length,r[k]['lower'],floor,span-floor,len(partners)])
if __name__=='__main__':make(*map(Path,sys.argv[1:4]))
