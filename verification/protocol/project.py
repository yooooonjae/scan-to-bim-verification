"""Orthographic linework and flat shading from reloaded IfcWall triangles, no inferred geometry."""
import numpy as np, ifcopenshell as ifc, ifcopenshell.geom as geom, open3d as o3d
from pathlib import Path
from matplotlib.image import imsave
from scipy.ndimage import maximum_filter,minimum_filter
import json
A=Path(__file__).resolve().parent
I=A/'inputs';D=A.parent/'review/data'
def load(tag):
    ref=tag=='reference'
    path=(I/'craslabbim.ifc' if ref else I/('cras_'+tag)/'cras_ifc4_original.ifc')
    rec=json.load(open(A/'output'/('ref.json' if ref else 'Original_'+tag+'_mesh.json')))
    import hashlib
    assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256']
    model=ifc.open(str(path));c=geom.settings();c.set(c.USE_WORLD_COORDS,True)
    T=np.loadtxt(I/'cras_icp.txt')
    pts=[];idx=[];ids=[];off=0
    for k,wall in enumerate(model.by_type('IfcWall')):
        shape=geom.create_shape(c,wall)
        v=np.array(shape.geometry.verts).reshape(-1,3)
        f=np.array(shape.geometry.faces).reshape(-1,3)
        if ref:v=v@T[:3,:3].T+T[:3,3]
        pts.append(v);idx.append(f+off);ids.extend([k]*len(f));off+=len(v)
    assert k+1==len(rec['spans'])
    return np.vstack(pts),np.vstack(idx),np.array(ids),rec
tags=['reference','legacy','current']
data=[load(t) for t in tags]
theta=np.deg2rad(58);phi=np.deg2rad(49)
u=np.array([np.cos(theta),np.sin(theta),0])
w=np.array([np.sin(theta)*np.cos(phi),-np.cos(theta)*np.cos(phi),np.sin(phi)])
v=np.cross(w,u)
allpt=np.vstack([t[0] for t in data])
lim=allpt@np.stack((u,v)).T
bmin=lim.min(0)-.45;bmax=lim.max(0)+.45
W=1530; H=round(W*(bmax[1]-bmin[1])/(bmax[0]-bmin[0]))
def draw(k):
    pt,idx,ids,meta=data[k]
    scene=o3d.t.geometry.RaycastingScene()
    scene.add_triangles(pt.astype('float32'),idx.astype('uint32'))
    rgb=np.ones((H,W,3));z=np.zeros((H,W));ix=z.copy()
    for start in range(0,H,150):
        end=min(H,start+150)
        xx=np.linspace(bmin[0],bmax[0],W)[None,:,None];yy=np.linspace(bmax[1],bmin[1],H)[start:end,None,None]
        ray=np.empty((end-start,W,6),'float32')
        ray[:,:,:3]=u*xx+v*yy+50*w;ray[:,:,3:]=-w
        res=scene.cast_rays(ray)
        norm=res['primitive_normals'].numpy()
        z[start:end]=res['t_hit'].numpy()
        hit=np.isfinite(z[start:end])
        face=res['primitive_ids'].numpy()[hit]
        ii=ids[face];ix[start:end][hit]=ii+1
        n=norm[hit]; n[(n@w)<0]*=-1
        a=np.array([.38,-.36,.85]);light=(.60+.40*np.clip(n@a,0,1))[:,None]
        light+=.12*np.abs(n[:,2:3])
        palette=np.tile(np.array([.60,.70,.75]),(len(ii),1))
        if k:
            accepted=[j for i,j in meta['assignment']['25']['pairs']]
            found=np.isin(ii,accepted)
            palette[found]=[.18,.56,.61]
            palette[~found]=[.91,.54,.33]
        rgb[start:end][hit]=np.minimum(1,light*palette+.075)
    outside=~np.isfinite(z);z[outside]=100.
    rim=(maximum_filter(ix,3)!=minimum_filter(ix,3))|(maximum_filter(z,3)-minimum_filter(z,3)>.13)
    rgb[rim & ~outside]*=.54
    imsave(D/('plate_'+tags[k]+'.png'),np.clip(rgb,0,1))
    print(tags[k],W,H)
for k in range(3):draw(k)
