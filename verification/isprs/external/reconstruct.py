"""Frozen phase-42 tiles and slab pass, replacing only the merger. Reads no reference."""
from prepare import np,sys,paths,sites,stamp,digest,json,hashlib
from spatial_ai.phase20_external_buildings_and_instance_eval import reconstruct_room_blind_ifc_elements,export_building_ifc4
from spatial_ai.phase24_bim_object_merger import merge_shared_walls as current,unify_storey_slabs
from merger_557f029 import merge_shared_walls as earlier
from collections import Counter
from copy import deepcopy
def fingerprint(objects):
    h=hashlib.sha256()
    for obj in objects:
        h.update(obj['ifc_class'].encode())
        for k in ['verts','faces']:h.update(np.ascontiguousarray(obj[k]).tobytes())
    return h.hexdigest()
def run(idx):
    _,_,d=paths(idx)
    meta=json.loads((d/'input.json').read_text())
    assert digest(d/'vox.npy')==meta['vox_sha']
    p=np.load(d/'vox.npy').astype(float)
    name=sites[idx-1]
    lo=p[:,:2].min(0);hi=p[:,:2].max(0)
    nx,ny=np.maximum(1,np.ceil((hi-lo)/8)).astype(int)
    print(stamp(),name,lo,hi,nx,ny)
    objs=[];tiles=[]
    for i in range(nx):
        for j in range(ny):
            x,y=lo+8*np.array([i,j])
            q=p[(p[:,0]>=x-.5)&(p[:,0]<=x+8.5)&(p[:,1]>=y-.5)&(p[:,1]<=y+8.5)]
            if len(q)<600:continue
            a,_=reconstruct_room_blind_ifc_elements(q,f'tile_{i}_{j}',use_concave=True,seed=42)
            tiles.append([i,j,len(q),len(a)])
            objs.extend(a)
            print(stamp(),tiles[-1],flush=True)
    info=dict(grid=[int(nx),int(ny)],tiles=tiles,counts=Counter(i['ifc_class'] for i in objs),candidate_hash=fingerprint(objs))
    for tag,merge in [('E',earlier),('C',current)]:
        items=deepcopy(objs);assert fingerprint(items)==info['candidate_hash']
        objects,_=merge(items,max_angle_deg=10.,max_offset_m=.28,min_z_overlap_frac=.55,min_u_overlap_m=.35)
        out,_=unify_storey_slabs(objects,z_tol_m=.22,wall_bridge_m=.14)
        f=d/(tag+'.ifc')
        log=export_building_ifc4(out,name+'_'+tag,f)
        info[tag]=dict(file=f.name,sha256=digest(f),candidate_hash=info['candidate_hash'],issues=log['schema_validation_issues'],classes=Counter(i['ifc_class'] for i in out))
        print(stamp(),tag,info[tag],flush=True)
    (d/'exports.json').write_text(json.dumps(info,indent=1)+'\n')
if __name__=='__main__':
    for i in map(int,sys.argv[1:]):run(i)
