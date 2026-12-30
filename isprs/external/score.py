"""Paired, fixed-frame scoring. No reference fitting, no rank-dependent filtering."""
from prepare import np,sys,paths,sites,stamp,digest,json,hashlib
import inspect,csv
from shapely.geometry import MultiPoint
import ifcopenshell as ifc,ifcopenshell.geom as geom
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree
from spatial_ai.phase19_exact_geometry_and_coord_audit import exact_global_point_to_mesh_distance as distance
from spatial_ai.phase26_independent_gt_eval import _sample_mesh_with_normals as sample
from spatial_ai import phase23_hybrid_ifc_validation as h
refclasses=('IfcWall','IfcSlab','IfcColumn','IfcStairFlight','IfcDoor','IfcWindow')
predclasses=('IfcWall','IfcSlab','IfcCovering','IfcBuildingElementProxy')
def load(path,classes):
    m=ifc.open(str(path))
    s=geom.settings();s.set(s.USE_WORLD_COORDS,True)
    objects=[];counts={};fail=[]
    for c in classes:
        counts[c]=len(m.by_type(c))
        for w in m.by_type(c):
            try:
                shape=geom.create_shape(s,w)
                v=np.array(shape.geometry.verts).reshape(-1,3)
                f=np.array(shape.geometry.faces,dtype='i4').reshape(-1,3)
                assert len(v) and len(f) and np.isfinite(v).all()
            except Exception:
                if c=='IfcWall' or classes==predclasses:raise
                fail.append([c,w.id()]);continue
            objects.append(dict(verts=v,faces=f,canonical_class=c,ifc_class=c,bbox_min=v.min(0),bbox_max=v.max(0)))
    return objects,dict(schema=m.schema,counts=counts,failed=fail)
def span(obj):
    r=MultiPoint(obj['verts'][:,:2]).minimum_rotated_rectangle
    return float(np.linalg.norm(np.diff(np.asarray(r.exterior.coords if r.geom_type=='Polygon' else r.coords),axis=0),axis=1).max())
def soup(objs):
    vs=[];fs=[];n=0
    for o in objs:
        vs.append(o['verts']);fs.append(o['faces']+n);n+=len(o['verts'])
    return np.vstack(vs),np.vstack(fs)
def match(gt,pred):
    record={};src=inspect.getsource(h.strict_hungarian_instance_eval)
    anchor='        row_ind, col_ind = linear_sum_assignment(cost)'
    assert src.count(anchor)==1
    ns=dict(vars(h),capture=record)
    exec(src.replace(anchor,anchor+'\n        capture["matrix"]=overlap_mat.copy()'),ns)
    check=ns['strict_hungarian_instance_eval'](pred,gt)[0]
    mat=record.get('matrix',np.zeros((len(gt),len(pred))))
    out={'positive':[[int(i),int(j),float(mat[i,j])] for i,j in zip(*np.nonzero(mat))]}
    spans=list(map(span,pred))
    for t in (10,25,50):
        i,j=linear_sum_assignment(np.where(mat>=t,100-mat,1e6))
        pairs=[[int(u),int(v)] for u,v in zip(i,j) if mat[u,v]>=t]
        matched={v for u,v in pairs}
        un=sum(s for i,s in enumerate(spans) if i not in matched)
        out[str(t)]=dict(pairs=pairs,tp=len(pairs),f1=200*len(pairs)/sum(mat.shape),unmatched_m=un,matched_m=sum(spans)-un)
    assert check['tp']==out['25']['tp']
    out.update(n=len(pred),total=sum(spans))
    return out
def points(vf,k):return sample(*vf,pts_per_m2=120,min_pts=8000,max_pts=30000,seed=k)[0]
def dist(p,vf):
    d,backend=distance(p,*vf)
    assert backend=='open3d_raycasting_local_f32' and np.isfinite(d).all()
    return d
def score(i):
    _,r,d=paths(i)
    meta=json.loads((d/'input.json').read_text())
    exports=json.loads((d/'exports.json').read_text())
    assert digest(r)==meta['files'][1]['sha256'] and digest(d/'vox.npy')==meta['vox_sha']
    cloud=np.load(d/'vox.npy').astype(float)
    kd=cKDTree(cloud)
    objs={};info={};out=dict(site=sites[i-1],geometry=info)
    objs['R'],info['R']=load(r,refclasses)
    for tag in ['E','C']:
        f=d/(tag+'.ifc')
        assert digest(f)==exports[tag]['sha256']
        objs[tag],info[tag]=load(f,predclasses)
        assert info[tag]['schema']=='IFC4'
        for key,n in exports[tag]['classes'].items():assert n==info[tag]['counts'][key]
    walls={k:[x for x in v if x['ifc_class']=='IfcWall'] for k,v in objs.items()}
    out['reference_m']=sum(map(span,walls['R']))
    out['reference_n']=len(walls['R'])
    print(stamp(),out,flush=True)
    for t in ('E','C'):
        out[t]=match(walls['R'],walls[t])
        print(t,out[t]['n'],out[t]['total'],out[t]['25']['f1'],flush=True)
    rows=[]
    for scope,group in [('model',objs),('wall',walls)]:
        mesh={k:soup(v) for k,v in group.items()}
        for seed in [42]+list(range(30)):
            ref=points(mesh['R'],seed);ds=kd.query(ref)[0];vis=ds<=.15
            if seed==42:
                v=mesh['R'][0]
                out[scope]=dict(visible=int(vis.sum()),total=len(ds),median=float(np.median(ds)),p95=float(np.percentile(ds,95)),lo=v.min(0).tolist(),hi=v.max(0).tolist())
                print(stamp(),scope,out[scope],flush=True)
            for t in ('E','C'):
                pred=points(mesh[t],seed)
                a,b=dist(pred,mesh['R']),dist(ref,mesh[t])
                for mm in (50,100):
                    u=(a<=mm*.001);w=(b<=mm*.001)
                    rows.append(dict(site=sites[i-1],scope=scope,seed=seed,tag=t,mm=mm,hp=int(u.sum()),np=len(u),hr=int(w[vis].sum()),nr=int(vis.sum()),hr_all=int(w.sum()),nr_all=len(w)))
    with (d/'surface.csv').open('w') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
    (d/'evaluation.json').write_text(json.dumps(out,indent=1)+'\n')
    print(stamp(),'DONE',len(rows),flush=True)
if __name__=='__main__':
    for i in map(int,sys.argv[1:]):score(i)
