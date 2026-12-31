"""P is an independent plane detector with a study-specific wall adapter, not a full BIM system."""
from common import *
import open3d as o3d,datetime,gc
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def prism(a,b,w,lo,hi,name):
    d=b-a
    assert np.isfinite([*a,*b,w,lo,hi]).all() and min(np.linalg.norm(d),w,hi-lo)>1e-8
    q=np.array([-d[1],d[0]])*w/(2*np.linalg.norm(d))
    v=np.array([[*p,z] for z in (lo,hi) for p in (a-q,b-q,b+q,a+q)])
    f=[[0,2,1],[0,3,2],[4,5,6],[4,6,7]]
    for i in range(4):
        j=(i+1)%4
        f.extend([[i,j,j+4],[i,j+4,i+4]])
    return dict(name=name,ifc_class='IfcWall',verts=v,faces=np.array(f,dtype='i4'))
def detect(site):
    src=Path('inputs')/site/'vox.npy'
    x=np.load(src).astype('float64')
    print(stamp(),site,len(x),'normals',flush=True)
    o3d.utility.random.seed(42)
    p=o3d.geometry.PointCloud(o3d.utility.Vector3dVector(x))
    p.estimate_normals(search_param=o3d.geometry.KDTreeSearchParamKNN(knn=30))
    p.orient_normals_towards_camera_location((x.min(0)+x.max(0))/2)
    print(stamp(),site,'planes',flush=True)
    boxes=p.detect_planar_patches(normal_variance_threshold_deg=60,coplanarity_deg=75,outlier_ratio=.75,min_plane_edge_length=1.,min_num_points=220,search_param=o3d.geometry.KDTreeSearchParamKNN(knn=30))
    rejected=[0,0];walls=[]
    for i,box in enumerate(boxes):
        n=box.R[:,2]
        if abs(n[2])>.25:
            rejected[0]+=1;continue
        t=np.array([-n[1],n[0]]);t/=np.linalg.norm(t)
        v=np.asarray(box.get_box_points());h=np.ptp(v[:,2]);w=np.ptp(v[:,:2]@t)
        if w*h<1.1 or h<1:
            rejected[1]+=1;continue
        c=box.center[:2]
        walls.append(prism(c-.5*w*t,c+.5*w*t,.12,v[:,2].min(),v[:,2].max(),f'P{i}'))
    assert len(boxes)==sum(rejected)+len(walls)
    rec=dict(site=site,vox_sha=shafile(src),patches=len(boxes),orientation_removed=rejected[0],size_removed=rejected[1],kept=len(walls))
    print(stamp(),rec,flush=True)
    if walls:
        path=Path('work')/site/'P.ifc'
        result=export_building_ifc4(walls,site+'_P',path)
        rec['issues']=result['schema_validation_issues']
        rec['ifc_sha']=shafile(path)
        assert not rec['issues'] and len(load(path))==len(walls)
    Path('addition/'+site+'_P_input.json').write_text(json.dumps(rec,indent=2))
    print(stamp(),site,'finished',flush=True)
if __name__=='__main__':detect(sys.argv[1])
