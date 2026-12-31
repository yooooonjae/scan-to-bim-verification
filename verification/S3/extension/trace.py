"""Reproduce a collapsed unmerged wall and recover its measured pre-snap profile."""
from common import *
from candidates import fingerprint
from spatial_ai import phase20_external_buildings_and_instance_eval as tile
from shapely.geometry import Polygon
from shapely.validation import explain_validity
import copy,pickle
def replay():
    cloud=np.load('inputs/GM/vox.npy').astype(float)
    u,v=cloud[:,:2].min(0)+8*np.array([3,6])
    q=cloud[(cloud[:,0]>=u-.5)&(cloud[:,0]<=u+8.5)&(cloud[:,1]>=v-.5)&(cloud[:,1]<=v+8.5)]
    target='tile_3_6_IfcWall_5'
    snap=tile.snap_wall_intersections
    history=[]
    def record(items,**kw):
        item=next(x for x in items if x['name']==target)
        history.append(copy.deepcopy(item))
        result=snap(items,**kw)
        history.append(copy.deepcopy(item))
        return result
    tile.snap_wall_intersections=record
    try:raw=tile.reconstruct_room_blind_ifc_elements(q,'tile_3_6',use_concave=True,seed=42)[0]
    finally:tile.snap_wall_intersections=snap
    old=[w for w in pickle.loads(Path('work/GM.pkl').read_bytes()) if w['room']=='tile_3_6']
    assert fingerprint(raw)==fingerprint(old)
    records=[]
    for item in history:
        a=Polygon(item['polygon_uv']);p=a.buffer(0)
        records.append(dict(points=len(q),profile_n=len(item['polygon_uv']),area=a.area,valid=bool(a.is_valid),buffer_area=p.area,parts=len(p.geoms) if hasattr(p,'geoms') else 1,largest=max(t.area for t in p.geoms) if hasattr(p,'geoms') else p.area))
    obj=next(w for w in raw if w['name']==target)
    r=history[0];poly=Polygon(r['polygon_uv'])
    path=Path('work/pre_snap.npz')
    np.savez(path,raw=np.asarray(r['polygon_uv']),origin=np.asarray(r['center'])+np.asarray(r['origin_world']),basis=r['basis'],depth=r['assumed_thickness_m'])
    result=dict(wall=target,candidate=fingerprint([obj]),tile=fingerprint(old),before=records[0],after=records[1])
    Path('extension/trace.json').write_text(json.dumps(result,indent=2))
    print(result,flush=True)
if __name__=='__main__':replay()
