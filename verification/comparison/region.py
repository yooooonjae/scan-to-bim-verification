"""Intersect original geometry with the same shared cells for every method."""
import ctypes as ct
import numpy as np
from pathlib import Path
from shapely.geometry import MultiPoint
from numpy.ctypeslib import ndpointer
def library(path):
    lib=ct.CDLL(str(Path(path).resolve()))
    arr=ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    lib.partition_grid.argtypes=[arr,ct.c_longlong]
    lib.partition_grid.restype=ct.c_longlong
    lib.copy_grid.argtypes=[arr]
    lib.copy_grid.restype=None
    return lib
def areas(t):
    return .5*np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1)
def pack(q):
    q=q.astype('int64')
    assert abs(q).max()<2**20
    return (q[:,0]*2**21+q[:,1])*2**21+q[:,2]
def divide(lib,t,h,off):
    assert np.isfinite(t).all()
    q=np.ascontiguousarray(t/h-off,dtype=float)
    n=lib.partition_grid(q,len(q))
    z=np.empty((n,12),float)
    lib.copy_grid(z)
    grid=z[:,:3]
    tri=z[:,3:].reshape(-1,3,3)
    assert (tri>=grid[:,None,:]-1e-9).all() and (tri<=grid[:,None,:]+1+1e-9).all()
    tri=(tri+off)*h
    a=areas(tri)
    mask=a>1e-12
    assert np.isclose(a[mask].sum(),areas(t).sum(),rtol=1e-8,atol=1e-8)
    return pack(grid[mask]),tri[mask],a[mask]
def midline(o):
    a=np.array(MultiPoint(o['verts'][:,:2]).minimum_rotated_rectangle.exterior.coords)
    edges=np.diff(a,axis=0)
    v=edges[np.argmax(np.linalg.norm(edges,axis=1))]
    pt=np.r_[a[:-1].mean(0),(o['bbox_min'][2]+o['bbox_max'][2])/2]
    return pt-np.r_[v/2,0],np.r_[v,0]
def length(o,cells,h,off):
    a,d=midline(o)
    ts=[0,1]
    for j in [0,1]:
        if abs(d[j])<1e-12:continue
        l,r=sorted([a[j]/h-off,(a[j]+d[j])/h-off])
        for k in range(int(np.floor(l))+1,int(np.ceil(r))):
            u=((k+off)*h-a[j])/d[j]
            if 0<u<1:ts.append(u)
    t=np.unique(ts)
    mid=(t[1:]+t[:-1])/2
    ids=pack(np.floor((a+mid[:,None]*d)/h-off))
    return float(np.linalg.norm(d)*np.diff(t)[np.isin(ids,cells)].sum())
def partition(lib,objects,h,off):
    return [(o,*divide(lib,o['verts'][o['faces']],h,off)) for o in objects]
def restrict(items,cells,h,off):
    result=[];s=0.;total=0.
    for o,ids,tri,a in items:
        m=np.isin(ids,cells)
        if o['ifc_class']=='IfcWall':s+=length(o,cells,h,off)
        if not np.any(m):continue
        v=tri[m].reshape(-1,3)
        result.append(dict(verts=v,faces=np.arange(len(v),dtype='i4').reshape(-1,3),
                    bbox_min=v.min(0),bbox_max=v.max(0),ifc_class=o['ifc_class'],canonical_class=o['ifc_class']))
        total+=float(a[m].sum())
    return result,s,total
def shared(ref,cloud,h,off):
    surf=np.unique(np.concatenate([i for o,i,t,a in ref]))
    scan=np.unique(np.concatenate([np.unique(pack(np.floor(p/h-off))) for p in np.array_split(cloud,16)]))
    return np.intersect1d(surf,scan),len(surf),len(scan)
if __name__=='__main__':
    import sys
    lib=library(sys.argv[1])
    t=np.array([[[0,0,0],[2,0,0],[2,1,0]],[[0,0,0],[2,1,0],[0,1,0]]],float)
    g,b,a=divide(lib,t,1,0)
    assert set(g)=={0,2**42} and abs(a[g==0].sum()-1)<1e-9
    o=dict(verts=t.reshape(-1,3),bbox_min=np.array([0,0,0]),bbox_max=np.array([2,1,.5]))
    assert length(o,[0],1,0)==1 and length(o,[],1,0)==0
    for h,off in [(1,0),(.5,0),(2,0),(1,.5)]:
        divide(lib,np.random.default_rng(42).uniform(-4,6,(180,3,3)),h,off)
    print('PASS. Area conservation, bounds, coplanar edges, half and empty span tests.')
