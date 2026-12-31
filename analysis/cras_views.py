"""Scientific illustrations of CRAS Lab, from registered IFC objects and 25 mm survey voxels."""
from pathlib import Path
import sys,hashlib
import numpy as np
import open3d as o3d
from scipy import ndimage as nd
from matplotlib import image as mi
from mesh_check import walls
from budget import network,plan,rank,intervals_for_list
from intervals import compare
from axes import read_axes
from verify import read

def data(root):
    T=np.loadtxt(root/'cras_icp.txt')
    a,e,h=read_axes(root/'ref.ifc',T)
    b,d,h2=read_axes(root/'C.ifc')
    required={x['model']:x['sha256'] for x in read('additional_inputs') if x['site']=='CRAS'}
    assert not e and not d and h==required['ref'] and h2==required['C']
    q,_,rows=compare(a,b)
    g=network(b,a)
    V,J=plan(g,rows,6)[0][6]
    O=rank([r['one'] for r in rows],6)
    assert (len(a),len(b),V,intervals_for_list(g,O,q['X'])[0])==(61,57,62108,54505)
    assert len(set(J)&set(O))==5
    diffO,=set(O)-set(J)
    diffJ,=set(J)-set(O)
    assert (rows[diffO]['lower'],rows[diffJ]['lower'])==(89,7692)
    assert intervals_for_list(g,set(J)&set(O),q['X'])[0]==54416
    for path,ax,tr in [(root/'ref.ifc',a,T),(root/'C.ifc',b,np.eye(4))]:
        ts=[];ids=[]
        for j,(gid,t) in enumerate(walls(path)):
            assert gid==ax[j].gid
            ts.append(t@tr[:3,:3].T+tr[:3,3]);ids.extend([j]*len(t))
        yield np.vstack(ts),np.array(ids),np.array(J),np.array(O)

class Camera:
    def __init__(self,width):
        self.W=width
        self.H=round(width*.79)
        self.center=np.array([9.16,8.04,.1])
        self.scale=width/32.4
        self.el=np.deg2rad(42)
        self.az=np.deg2rad(32)
        ca,sa,ce,se=np.cos(self.az),np.sin(self.az),np.cos(self.el),np.sin(self.el)
        self.right=np.array([-sa,ca,0.])
        self.down=np.array([se*ca,se*sa,-ce])
        self.eye=np.array([ce*ca,ce*sa,se])
    def project(self,p):
        return ((p-self.center)@np.stack([self.right,self.down,self.eye]).T)*self.scale+[self.W/2,self.H/2,0]
    def cast(self,t):
        world=o3d.t.geometry.RaycastingScene(nthreads=2)
        world.add_triangles(t.reshape(-1,3).astype(np.float32),np.arange(3*len(t),dtype=np.uint32).reshape(-1,3))
        px=(np.arange(self.W)+.5-self.W/2)/self.scale
        out=[]
        for offset in range(0,self.H,160):
            py=(np.arange(offset,min(offset+160,self.H))+.5-self.H/2)/self.scale
            start=self.center+self.eye*45+px[None,:,None]*self.right+py[:,None,None]*self.down
            rays=np.concatenate([start,np.broadcast_to(-self.eye,start.shape)],axis=-1)
            obj=world.cast_rays(o3d.core.Tensor(rays.astype(np.float32)),nthreads=2)
            out.append([obj[k].numpy() for k in ['t_hit','primitive_ids','primitive_normals']])
        depth,tri,normal=[np.concatenate(cat) for cat in zip(*out)]
        return depth,tri,normal
    def walls(self,t,ids):
        z,idx,N=self.cast(t)
        mask=np.isfinite(z);idx[~mask]=0
        group=np.where(mask,ids[idx],-1)
        # Two-sided orientation toward viewer, with a raking directional key light.
        N*=np.where(N@self.eye<0,-1.,1.)[:,:,None]
        light=np.array([.78,-.32,.89])
        z0=np.where(mask,z,90)
        crease=np.zeros_like(mask)
        for di,dj in [(0,-1),(1,0)]:
            p=np.roll(z0,(di,dj),axis=(0,1))
            crease|=(np.abs(z0-p)>.14)|(mask&(np.sum(N*np.roll(N,(di,dj),axis=(0,1)),axis=-1)<.87))
        crease=nd.maximum_filter(crease,size=max(1,int(self.scale*.036)))
        # Smooth ambient shadow term on projected wall faces. Empty background stays white.
        ambient=np.zeros_like(z0)
        for r in [.13,.40,.90]:
            offset=int(round(self.scale*r))
            for u,v in [(1,0),(0,1),(-1,0),(0,-1)]:
                dz=z0-np.roll(z0,(offset*u,offset*v),axis=(0,1))
                ambient+=np.where((dz>r*.55)&(dz<3),1/12,0.)
        ambient=nd.gaussian_filter(ambient,max(.8,self.scale*.09))
        brightness=.72+.37*(N@light)-.32*ambient
        brightness=np.clip(brightness,.47,1.15)
        high=np.maximum(0,N[:,:,2])**4
        return group,mask,brightness,high,crease
    def paint(self,scene,colors):
        group,mask,brightness,high,edge=scene
        base=np.asarray(colors[0],dtype=float)[None,None,:]*np.ones((*group.shape,1),dtype=np.float32)
        for selected,shade in colors[1:]:base[np.isin(group,selected)]=shade
        out=base*brightness[:,:,None]
        out+=(255-out)*high[:,:,None]*.28
        out[~mask]=255
        out[edge&mask]=np.clip(out[edge&mask]*.48+np.array([4.,10.,14.]),0,244)
        return np.clip(out,0,255).astype('uint8')
    def scan(self,vox):
        # No entity labels. Clip the ceiling only in this explanatory view.
        xyz=vox[vox[:,2]<1.35]
        cloud=self.project(xyz)
        x,y=cloud[:,:2].astype(int).T
        keep=(x>=0)&(x<self.W)&(y>=0)&(y<self.H)
        pix=np.full((self.H,self.W),-1.e6,dtype=np.float32)
        np.maximum.at(pix,(y[keep],x[keep]),cloud[keep,2])
        D=nd.maximum_filter(pix,size=max(2,round(self.scale*.042)))
        hit=D>-1.e5
        yy=(np.arange(self.H)[:,None]-self.H/2)
        z=self.center[2]+(D*self.eye[-1]+yy*self.down[-1])/self.scale
        c=np.clip((z+1.22)/2.53,0,1)
        lut=np.array([[187,206,212],[93,142,159],[36,118,137],[24,76,98],[27,50,69]])
        img=np.stack([np.interp(c,np.linspace(0,1,len(lut)),line) for line in lut.T],axis=2)
        img[~hit]=255
        return np.clip(img,0,255).astype('uint8')

def draw(ref,candidate,vox,out,width):
    out.mkdir(exist_ok=True,parents=True)
    cam=Camera(width)
    def export(name,arr):mi.imsave(out/(name+'.png'),arr)
    t,i,J,O=ref
    if width<=2500:
        export('cloud',cam.scan(vox))
        export('ref',cam.paint(cam.walls(t,i),[(145,180,194)]))
    t,i,J,O=candidate
    scene=cam.walls(t,i)
    same=sorted(set(J)&set(O))
    for rule,S in [('original',O),('joint',J)]:
        diff=sorted(set(S)-set(same))
        # Closely spaced duplicate faces can occlude the exchanged object.
        # Use the same projected triangles, composited over the other objects.
        base=cam.paint(scene,[(196,211,218),(same,(37,107,132))])
        selected=cam.walls(t[np.isin(i,diff)],np.zeros(np.isin(i,diff).sum(),dtype=int))
        ink=cam.paint(selected,[(243,118,37)])
        mask=selected[1]
        base[mask]=.18*base[mask]+.82*ink[mask]
        if width<=2500:
            export(rule,base)
        else:
            cx,cy=(.53,.480) if rule=='original' else (.886,.545)
            dx,dy=204/(228*2.75),77/(228*.79*2.75)
            x0,y0=min(.977-dx,cx-dx/2),cy-dy/2
            export(rule+'_detail',base[round(y0*cam.H):round((y0+dy)*cam.H),round(x0*cam.W):round((x0+dx)*cam.W)])
        mid=t[np.isin(i,diff)].reshape(-1,3)
        print(rule,'mesh bounds in view',np.round(cam.project((mid.min(0)+mid.max(0))*.5)/[cam.W,cam.H,1],3))
if __name__=='__main__':
    root=Path(sys.argv[1])
    draw(*data(root),np.load(root/'vox.npy'),Path(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 1930)
