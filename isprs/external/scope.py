"""Additional scope diagnostic. Recheck totals on actual reloaded wall meshes."""
import numpy as np,sys,json,csv
from pathlib import Path
from prepare import paths,sites,digest
import ifcopenshell as ifc,ifcopenshell.geom as geom,ifcopenshell.validate as val
from shapely import MultiPoint
def read(p,validate=False):
    m=ifc.open(str(p));cfg=geom.settings();cfg.set(cfg.USE_WORLD_COORDS,True)
    if validate:
        assert m.schema=='IFC4';log=val.json_logger();val.validate(m,log,express_rules=True);assert len(log.statements)==0
    a=[]
    for w in m.by_type('IfcWall'):
        mesh=geom.create_shape(cfg,w)
        v=np.array(mesh.geometry.verts).reshape(-1,3)
        hull=MultiPoint(v[:,:2]).minimum_rotated_rectangle
        rect=np.asarray(hull.exterior.coords)
        a.append([v[:,2].min(),v[:,2].max(),max(np.linalg.norm(rect[i+1]-rect[i]) for i in range(4))])
    return np.array(a)
def scope(i):
    z,r,d=paths(i);e=json.loads((d/'evaluation.json').read_text())
    b=json.loads((d/'exports.json').read_text())
    a=read(r)
    lo,hi=a[:,0].min()-.15,a[:,1].max()+.15
    assert len(a)==e['reference_n'] and abs(a[:,2].sum()-e['reference_m'])<1e-7
    z=np.load(d/'vox.npy',mmap_mode='r')[:,2].astype('f8')
    o=dict(site=sites[i-1],voxels=len(z),outside=int(((z<lo)|(z>hi)).sum()))
    for t in 'EC':
        f=d/(t+'.ifc');assert digest(f)==b[t]['sha256']
        v=read(f,True);u=(v[:,0]>hi)|(v[:,1]<lo)
        assert len(v)==e[t]['n'] and abs(v[:,2].sum()-e[t]['total'])<1e-7
        for k in ['10','25','50']:
            m=[j for _,j in e[t][k]['pairs']]
            assert not any(u[m])
            assert abs(v[m,2].sum()-e[t][k]['matched_m'])<1e-7
        o[t+'outside_n']=int(u.sum());o[t+'outside_m']=float(v[u,2].sum())
    print(o,flush=True)
    (d/'scope.json').write_text(json.dumps(o,indent=1)+'\n')
if __name__=='__main__':
    for i in map(int,sys.argv[1:]):scope(i)
