"""Represent a quantifiable IFC wall with a plan axis and a vertical interval."""
from dataclasses import dataclass, replace
from pathlib import Path
import hashlib
import numpy as np
import ifcopenshell
import ifcopenshell.geom as geom
from shapely.geometry import MultiPoint

@dataclass(frozen=True)
class Axis:
    center: np.ndarray
    direction: np.ndarray
    length: int  # mm
    low: float
    high: float
    gid: str

    def split(self):
        a = self.length // 2
        b = self.length - a
        if min(a,b) <= 0:
            raise ValueError("Axis too short to split")
        return (replace(self, center=self.center-self.direction*b/2000, length=a),
                replace(self, center=self.center+self.direction*a/2000, length=b))

def read_axes(path, transform=None):
    cfg=geom.settings()
    cfg.set(cfg.USE_WORLD_COORDS, True)
    model=ifcopenshell.open(str(path))
    out=[]
    excluded=[]
    for w in model.by_type("IfcWall"):
        try:
            shape=geom.create_shape(cfg,w)
        except RuntimeError as err:
            excluded.append((w.GlobalId,str(err)))
            continue
        v=np.asarray(shape.geometry.verts).reshape(-1,3)
        if transform is not None:
            v=v@transform[:3,:3].T+transform[:3,3]
        assert len(v) and np.isfinite(v).all()
        box=MultiPoint(v[:,:2]).minimum_rotated_rectangle
        if box.geom_type!="Polygon" or np.ptp(v[:,2])<=0:
            excluded.append((w.GlobalId,"degenerate box"))
            continue
        corners=np.array(box.exterior.coords)[:4]
        edges=np.roll(corners,-1,axis=0)-corners
        lengths=np.linalg.norm(edges,axis=1)
        j=np.argmax(lengths)
        n=int(round(1000*lengths[j]))
        assert n>0
        out.append(Axis(corners.mean(axis=0),edges[j]/lengths[j],n,
                        float(v[:,2].min()),float(v[:,2].max()),w.GlobalId))
    assert out
    return out,excluded,hashlib.sha256(Path(path).read_bytes()).hexdigest()

def bins(axes,step):
    lengths=np.array([a.length for a in axes],dtype=np.int64)
    counts=(lengths+step-1)//step
    owner=np.repeat(np.arange(len(axes)),counts)
    local=np.arange(len(owner))-(np.cumsum(counts)-counts)[owner]
    size=lengths[owner]/counts[owner]
    cap=np.rint((local+1)*size).astype(np.int64)-np.rint(local*size).astype(np.int64)
    origin=np.stack([a.center for a in axes])[owner]
    directions=np.stack([a.direction for a in axes])[owner]
    shift=((local+.5)*size-lengths[owner]/2)/1000
    xy=origin+directions*shift[:,None]
    lo=np.array([a.low for a in axes])[owner]
    hi=np.array([a.high for a in axes])[owner]
    assert np.array_equal(np.bincount(owner,weights=cap),lengths) and min(cap)>0
    return xy,directions,lo,hi,cap,owner
