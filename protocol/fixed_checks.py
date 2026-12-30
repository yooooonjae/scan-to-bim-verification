"""Read fixed IFCs only. This optional geometry audit requires the local inputs and earlier code."""
from pathlib import Path
import numpy as np, csv,hashlib,sys,json,datetime
import ifcopenshell as ifc,ifcopenshell.geom as geom
from shapely.geometry import MultiPoint
from scipy.spatial import cKDTree
A=Path(__file__).resolve().parent
sys.path.insert(0,str(A/'code'))
from spatial_ai import phase38_cras_lab_external_eval as q
from spatial_ai import phase42_per_method_ifc_and_workload as x
I=A/'inputs';O=A/'output';E=A.parent/'review/data'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(n,rows):
    with open(O/n,'w') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
schema={r['path']:r for r in csv.DictReader(open(E/'ifc_schema.csv'))}
sources={r['path']:r for r in csv.DictReader(open(E/'sources.csv'))}
tags=['legacy','current']
def geomobj(o):
    cfg=geom.settings();cfg.set(cfg.USE_WORLD_COORDS,True)
    s=geom.create_shape(cfg,o)
    v=np.asarray(s.geometry.verts,dtype=float).reshape(-1,3)
    f=np.asarray(s.geometry.faces,dtype=np.int32).reshape(-1,3)
    assert v.size and f.size and np.isfinite(v).all()
    return v,f
def apt():
    rows=[]
    for b in 'CD':
        for t in ['reference']+tags:
            for mode in (['reference'] if t=='reference' else ['Baseline_PerRoom','Phase24B_Merged']):
                name=f'Apartment{b}_{mode}.ifc'
                p=I/'apt'/(f'apartment{b}_HL2_reference.ifc' if t=='reference' else t+'/'+name)
                if t=='reference':
                    assert hashlib.md5(p.read_bytes()).hexdigest()==sources[p.name]['copy_md5']
                else:assert sha(p)==schema['apt_'+t+'/ifc/'+name]['sha256']
                f=ifc.open(str(p));spans=[]
                for o in f.by_type('IfcElement'):
                    if o.is_a() not in ['IfcWall','IfcWallStandardCase']:continue
                    v,_=geomobj(o)
                    poly=MultiPoint(v[:,:2]).minimum_rotated_rectangle
                    s=float(np.linalg.norm(np.diff(np.array(poly.exterior.coords),axis=0),axis=1).max())
                    spans.append(s)
                    rows.append(dict(building='Apartment'+b,tag=t,mode=mode,index=len(spans)-1,span_m=s,ifc_sha256=sha(p)))
                assert len(spans)==({'C':29,'D':37}[b] if t=='reference' else int(schema['apt_'+t+'/ifc/'+name]['IfcWall']))
                print(b,t,mode,len(spans),sum(spans))
    save('apartment_spans.csv',rows)
def soup(p):
    f=ifc.open(str(p));vs=[];fs=[];n=0
    for cls in ['IfcWall','IfcSlab','IfcCovering','IfcBuildingElementProxy']:
        for o in f.by_type(cls):
            v,tri=geomobj(o)
            vs.append(v);fs.append(tri+n);n+=len(v)
    return np.vstack(vs),np.vstack(fs)
def repeated():
    files=[I/'craslabbim.ifc',I/'cras_icp.txt',I/'cras_25mm_cache.npy']
    p=np.load(files[-1]).astype(float);T=np.loadtxt(files[1]);kd=cKDTree(p)
    # Rebuild reference from the IFC, bypassing the development pickle.
    inst,v,f=q.load_cras_gt_components(files[0],shift_xyz=np.zeros(3))
    v=v@T[:3,:3].T+T[:3,3]
    outputs={}
    base={z['tag']:z for z in map(json.loads,(E/'cras_paired.jsonl').read_text().splitlines()) if z['method']=='Original'}
    for t in tags:
        path='cras_'+t+'/cras_ifc4_original.ifc'
        files.append(I/path);assert sha(I/path)==schema[path]['sha256']
        outputs[t]=soup(I/path)
    hashes={str(h.relative_to(I)):sha(h)for h in files}
    (O/'fixed_inputs.json').write_text(json.dumps(hashes,indent=2)+'\n')
    def sample(a,b,s):return x._sample_mesh_with_normals(a,b,pts_per_m2=120,min_pts=8000,max_pts=30000,seed=s)[0]
    def dist(z,a,b):
        d,k=x.exact_global_point_to_mesh_distance(z,a,b)
        assert k=='open3d_raycasting_local_f32' and np.isfinite(d).all()
        return d
    trials=[]
    for seed in [42]+list(range(30)):
        ref=sample(v,f,seed);obs=ref[kd.query(ref)[0]<=.15]
        results=[]
        for tag,(pv,pf) in outputs.items():
            pred=sample(pv,pf,seed)
            d1,d2=dist(pred,v,f),dist(obs,pv,pf)
            for mm in [50,100]:
                hp,hr=int((d1<=mm/1000).sum()),int((d2<=mm/1000).sum())
                f1=200*hp*hr/(hp*len(obs)+hr*len(pred))
                trials.append(dict(seed=seed,tag=tag,mm=mm,hp=hp,np=len(pred),hr=hr,nr=len(obs),ref_total=len(ref),f1=f1))
                results.append(round(f1,3))
                if seed==42:assert round(f1,2)==base[tag][f'obs_f1_{mm}mm'],(tag,mm,f1)
        print(now(),seed,results,flush=True)
    save('surface_resampling.csv',trials)
if __name__=='__main__':
    print(now(),'START');apt();repeated();print(now(),'DONE')
