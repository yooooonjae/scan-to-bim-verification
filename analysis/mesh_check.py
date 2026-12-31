"""A secondary measurement in square metres, independent of the matching graph."""
import numpy as np
import ifcopenshell, ifcopenshell.geom
import open3d as o3d

def walls(path):
    m=ifcopenshell.open(str(path))
    cfg=ifcopenshell.geom.settings()
    cfg.set(cfg.USE_WORLD_COORDS,True)
    for w in m.by_type("IfcWall"):
        shape=ifcopenshell.geom.create_shape(cfg,w)
        mesh=shape.geometry
        vert=np.array(mesh.verts).reshape(-1,3)
        face=np.array(mesh.faces,dtype=np.int64).reshape(-1,3)
        assert len(face) and face.min()>=0 and face.max()<len(vert)
        yield w.GlobalId,vert[face]

def target(path):
    mesh=np.vstack([t for key,t in walls(path)])
    center=mesh.mean(axis=(0,1))
    world=o3d.t.geometry.RaycastingScene(nthreads=1)
    world.add_triangles((mesh-center).reshape(-1,3).astype(np.float32),
                   np.arange(3*len(mesh),dtype=np.uint32).reshape(-1,3))
    return world,center

def areas(path,scene,seed=42,n=4096):
    world,center=scene
    out=[]
    ids=[]
    rng=np.random.default_rng(seed)
    for key,t in walls(path):
        a=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0])
        w=np.linalg.norm(a,axis=1)
        keep=(w>0)&(np.abs(a[:,2])<=.25*w)
        t=t[keep]
        w=w[keep]
        if not len(w):
            out.append([0.,0.,0.,0.])
        else:
            tri=t[rng.choice(len(w),n,p=w/w.sum())]
            x=rng.random((n,2))
            u=np.sqrt(x[:,0])
            v=x[:,1]
            sample=np.stack([1-u,u*(1-v),u*v],axis=1)
            pts=np.einsum('ni,nij->nj',sample,tri)-center
            d=world.compute_distance(pts.astype(np.float32),nthreads=1).numpy()
            area=.5*w.sum()
            out.append([area]+[area*np.mean(d>r) for r in (.05,.10,.20)])
        ids.append(key)
    return ids,np.array(out)

if __name__=='__main__':
    from study import SITES,Path,sys
    base,patch,band,out=map(Path,sys.argv[1:])
    out.mkdir(exist_ok=True,parents=True)
    for site in SITES:
        g=target(base/site/'ref.ifc')
        for model,root in [('E',base),('C',base),('B',band),('P',patch)]:
            path=root/site/(model+'.ifc')
            ids,a=areas(path,g)
            ids2,replicate=areas(path,g,seed=84)
            assert ids==ids2
            np.savez(out/(site+'_'+model+'.npz'),ids=ids,areas=a,replicate=replicate)
            print(site,model,len(ids),np.sum(a[:,0]==0),flush=True)
