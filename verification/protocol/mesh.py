"""Blind to method during per-pair scoring. Compare all IfcWall meshes with the 61 aligned CRAS reference walls."""
from pathlib import Path
import numpy as np,sys,json,hashlib,inspect,datetime,csv
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree
import ifcopenshell as ifc,ifcopenshell.geom as geom,ifcopenshell.validate as validator
from shapely.geometry import MultiPoint
A=Path(__file__).resolve().parent
sys.path.insert(0,str(A/'code'))
from spatial_ai import phase23_hybrid_ifc_validation as h
from spatial_ai import phase42_per_method_ifc_and_workload as x
I=A/'inputs';O=A/'output'
T=np.loadtxt(I/'cras_icp.txt')
cloud=np.load(I/'cras_25mm_cache.npy').astype(np.float64)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p,ref=False):
    model=ifc.open(str(p))
    cfg=geom.settings();cfg.set(cfg.USE_WORLD_COORDS,True)
    arr=[];spans=[]
    for o in model.by_type('IfcWall'):
        s=geom.create_shape(cfg,o)
        v=np.array(s.geometry.verts,dtype=float).reshape(-1,3)
        f=np.array(s.geometry.faces,dtype=np.int32).reshape(-1,3)
        if ref:v=v@T[:3,:3].T+T[:3,3]
        assert len(f) and np.isfinite(v).all()
        arr.append(dict(verts=v,faces=f,canonical_class='IfcWall',ifc_class='IfcWall',bbox_min=v.min(0),bbox_max=v.max(0)))
        hull=MultiPoint(v[:,:2]).minimum_rotated_rectangle
        if hull.geom_type=='Polygon':
            rect=np.array(hull.exterior.coords)
            vec=np.diff(rect,axis=0);lens=np.linalg.norm(vec,axis=1)
            long=vec[np.argmax(lens)]
            centre=rect[:4].mean(0)
        else:
            assert hull.geom_type=='LineString'
            ends=np.array(hull.coords)
            long=ends[-1]-ends[0];centre=ends.mean(0)
        spans.append(dict(xy=max(np.ptp(v[:,:2],axis=0)),oriented=float(np.linalg.norm(long)),ends=[(centre-long/2).tolist(),(centre+long/2).tolist()]))
    return arr,spans
def soup(items):
    vs=[];fs=[];n=0
    for o in items:
        vs.append(o['verts']);fs.append(o['faces']+n);n+=len(o['verts'])
    v,f=np.vstack(vs),np.vstack(fs)
    return v,f,x._sample_mesh_with_normals(v,f,pts_per_m2=120.,min_pts=8000,max_pts=30000,seed=42)[0]
ref_path=I/'craslabbim.ifc'
gt,gs=load(ref_path,True)
assert len(gt)==61 and abs(sum(i['xy'] for i in gs)-228.754929162)<1e-5
gv,gf,gp=soup(gt)
visible=cKDTree(cloud).query(gp)[0]<=.15
record={}
src=inspect.getsource(h.strict_hungarian_instance_eval)
anchor='        row_ind, col_ind = linear_sum_assignment(cost)'
assert src.count(anchor)==1
ns=dict(vars(h),capture=record)
exec(src.replace(anchor,anchor+'\n        capture["overlap"]=overlap_mat.copy()'),ns)
match=ns['strict_hungarian_instance_eval']
def summarize(matrix,t):
    i,j=linear_sum_assignment(np.where(matrix>=t,100-matrix,1e6))
    pairs=[[int(u),int(v)] for u,v in zip(i,j) if matrix[u,v]>=t]
    n=len(pairs);ng,npred=matrix.shape
    return dict(tp=n,fp=npred-n,fn=ng-n,f1=round(200*n/(ng+npred),2),pairs=pairs,excess=int(np.maximum((matrix>=t).sum(1)-1,0).sum()))
def surface(pred):
    pv,pf,pp=soup(pred)
    a=x.exact_global_point_to_mesh_distance(pp,gv,gf)[0]
    b=x.exact_global_point_to_mesh_distance(gp[visible],pv,pf)[0]
    out={}
    for t in (50,100):
        hp=int((a<=t/1000).sum());hr=int((b<=t/1000).sum())
        out[t]=dict(hp=hp,hr=hr,np=len(a),nr=len(b),f1=round(200*hp*hr/(hp*len(b)+hr*len(a)),2) if hp+hr else 0.)
    return out
methods=['Original','Random','Fast','Light','Arch','Bisection','RD']
baseline=list(map(json.loads,(A.parent/'review/data/cras_paired.jsonl').read_text().splitlines()))
(O/'ref.json').write_text(json.dumps(dict(sha256=sha(ref_path),spans=gs)))
for m in methods:
    for tag in ('legacy','current'):
        dst=O/(m+'_'+tag+'_mesh.json')
        if dst.exists():continue
        new=m in methods[-2:]
        path=(O if new else I)/('cras_'+tag)/('cras_ifc4_'+m.lower()+'.ifc')
        row=json.loads((path.parent/(m+'.json')).read_text()) if new else next(r for r in baseline if r['method']==m and r['tag']==tag)
        objs,spans=load(path)
        assert len(objs)==row['wall_pred']
        assert abs(sum(i['xy'] for i in spans)-row['wall_sum'])<.01
        record.clear()
        agreement=match(objs,gt)[0]
        mat=record['overlap']
        stats={s:summarize(mat,s) for s in [10,25,50]}
        assert stats[25]['tp']==agreement['tp'] and stats[25]['f1']==agreement['f1_pct'] and stats[25]['excess']==agreement['duplicates']
        surf=surface(objs)
        if new:
            mo=ifc.open(str(path)); log=validator.json_logger();validator.validate(mo,log,express_rules=True)
            (O/(m+'_'+tag+'_schema.json')).write_text(json.dumps(dict(path=str(path.relative_to(O)),ifc_schema=mo.schema,**{'Ifc'+k:len(mo.by_type('Ifc'+k)) for k in ['Wall','Slab','Door','Column','StairFlight','BuildingElementProxy']},issues=len(log.statements))))
            assert len(log.statements)==0,str(log.statements)[:300]
        sparse=[[int(i),int(j),float(mat[i,j])] for i,j in zip(*np.nonzero(mat))]
        result=dict(method=m,tag=tag,sha256=sha(path),input_sha256=row['input_sha256'],spans=spans,positive_overlaps=sparse,assignment=stats,wall_surface=surf)
        dst.write_text(json.dumps(result))
        print(datetime.datetime.now().isoformat(),m,tag,len(spans),stats[25]['tp'],stats[25]['f1'],round(sum(i['oriented'] for i in spans),2),surf[50]['f1'],surf[100]['f1'],flush=True)
print('DONE')
