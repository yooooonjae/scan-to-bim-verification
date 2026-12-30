"""Shared IfcWall geometry and the original one-to-one matching rule."""
from pathlib import Path
import sys, numpy as np, ifcopenshell as ifc, ifcopenshell.geom as geom
import json,hashlib,inspect,csv
from scipy.optimize import linear_sum_assignment
from shapely.geometry import MultiPoint
sys.path.insert(0,'work/code')
from spatial_ai import phase23_hybrid_ifc_validation as h
from spatial_ai.phase20_external_buildings_and_instance_eval import export_building_ifc4
def load(path,transform=None):
    model=ifc.open(str(path))
    cfg=geom.settings();cfg.set(cfg.USE_WORLD_COORDS,True)
    out=[]
    for w in model.by_type('IfcWall'):
        shape=geom.create_shape(cfg,w)
        v=np.asarray(shape.geometry.verts).reshape(-1,3)
        f=np.asarray(shape.geometry.faces,dtype=np.int32).reshape(-1,3)
        if transform is not None:v=v@transform[:3,:3].T+transform[:3,3]
        assert len(v) and len(f) and np.isfinite(v).all()
        out.append(dict(verts=v,faces=f,canonical_class='IfcWall',ifc_class='IfcWall',bbox_min=v.min(0),bbox_max=v.max(0)))
    return out
def ref(site):
    folder=Path('inputs')/site
    return load(folder/'ref.ifc',np.loadtxt(folder/'cras_icp.txt') if site=='CRAS' else None)
def span(obj):
    r=MultiPoint(obj['verts'][:,:2]).minimum_rotated_rectangle
    return float(np.linalg.norm(np.diff(np.asarray(r.exterior.coords if r.geom_type=='Polygon' else r.coords),axis=0),axis=1).max())
def assignment(gt,pr):
    record={};src=inspect.getsource(h.strict_hungarian_instance_eval)
    anchor='        row_ind, col_ind = linear_sum_assignment(cost)'
    assert src.count(anchor)==1
    ns=dict(vars(h),capture=record)
    exec(src.replace(anchor,anchor+'\n        capture["overlap"]=overlap_mat.copy()'),ns)
    chk=ns['strict_hungarian_instance_eval'](pr,gt)[0]
    m=record['overlap']
    i,j=linear_sum_assignment(np.where(m>=25,100-m,1e6))
    pairs=[[int(u),int(v)] for u,v in zip(i,j) if m[u,v]>=25]
    assert len(pairs)==chk['tp']
    return pairs,[[int(i),int(j),float(m[i,j])] for i,j in zip(*np.nonzero(m))]
def dump(path,rows):
    with open(path,'w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def shafile(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
