"""Object-wise elevations, signed span balance and complete-case solid volume."""
from common import *
import open3d as o3d,shapely
from shapely.geometry import Polygon
def measures(obj):
    v,f=obj['verts'],obj['faces']
    r=MultiPoint(v[:,:2]).minimum_rotated_rectangle
    q=np.array(r.exterior.coords if r.geom_type=='Polygon' else r.coords)
    e=np.diff(q,axis=0);axis=e[np.linalg.norm(e,axis=1).argmax()];L=np.linalg.norm(axis)
    yz=np.column_stack((v[:,:2]@(axis/L),v[:,2]))
    triangles=shapely.polygons(yz[f])
    area=float(shapely.union_all(triangles[shapely.area(triangles)>1e-12]).area)
    assert 0<area<=L*np.ptp(v[:,2])+1e-5
    # Weld identical coordinates only. No closing, hole filling or envelope extrusion.
    u,j=np.unique(v,axis=0,return_inverse=True)
    f=j.reshape(-1)[f].astype('i4')
    mesh=o3d.geometry.TriangleMesh(o3d.utility.Vector3dVector(u-u.mean(0)),o3d.utility.Vector3iVector(f))
    status='ok';vol=None
    if not mesh.is_edge_manifold(allow_boundary_edges=False):status='boundary_or_nonmanifold'
    elif not mesh.is_vertex_manifold():status='nonmanifold_vertex'
    elif not mesh.is_orientable():status='orientation'
    elif len(mesh.cluster_connected_triangles()[1])!=1:status='multiple_shells'
    elif not mesh.is_watertight():status='not_watertight'
    elif not mesh.orient_triangles():status='orientation'
    else:
        a,b,c=np.asarray(mesh.vertices)[np.asarray(mesh.triangles)].transpose(1,0,2)
        V=abs(np.sum(np.einsum('ij,ij->i',a,np.cross(b,c)))/6)
        assert np.isclose(V,abs(mesh.get_volume()),rtol=1e-7,atol=1e-9)
        if V>1e-10:vol=V
        else:status='degenerate'
    return float(L),area,vol,status
def run():
    rows=[];sums=[];balance=[];assigned={}
    for site in ['CRAS','TUB1','TUB2','Fire-Brigade','UVigo','UoM','GM']:
        g=ref(site)
        for tag in 'REC':
            pr=g if tag=='R' else load('inputs/'+site+'/'+tag+'.ifc')
            vals=[measures(o) for o in pr]
            for i,(l,a,v,s) in enumerate(vals):
                rows.append(dict(site=site,model=tag,index=i,span=l,area=a,volume=v,status=s))
            L=np.array([l for l,a,v,s in vals])
            A=sum(a for l,a,v,s in vals)
            nvalid=sum(v is not None for l,a,v,s in vals)
            V=sum(v for l,a,v,s in vals) if nvalid==len(pr) else None
            if tag=='R':refL=L;refA=A;refV=V
            else:
                p,ov=assignment(g,pr)
                assigned[site+'_'+tag]=dict(pairs=p,positive=ov)
                x,y=zip(*p)
                mat=L[list(y)].sum()-refL[list(x)].sum()
                up=L[[i for i in range(len(L)) if i not in y]].sum()
                ug=refL[[i for i in range(len(refL)) if i not in x]].sum()
                assert abs(mat+up-ug-(L.sum()-refL.sum()))<1e-7
                balance.append(dict(site=site,model=tag,tp=len(p),diff_matched=mat,unmatched_pred=up,unmatched_ref=ug,total=L.sum()-refL.sum(),ref=refL.sum()))
            sums.append(dict(site=site,model=tag,n=len(pr),span=L.sum(),span_err=100*abs(L.sum()/refL.sum()-1),area=A,area_err=100*abs(A/refA-1),valid=nvalid,volume=V,volume_err=100*abs(V/refV-1) if V and refV else None))
            print(sums[-1],flush=True)
    dump('addition/object_measures.csv',rows);dump('addition/totals.csv',sums);dump('addition/balance.csv',balance)
    Path('addition/assignments.json').write_text(json.dumps(assigned))
if __name__=='__main__':run()
