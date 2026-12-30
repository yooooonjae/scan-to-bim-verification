"""Run in the analysis root with S1/isprs/analysis/code copied to work/code."""
from pathlib import Path
import sys, numpy as np, pickle,hashlib,json,datetime
sys.path.insert(0,'work/code')
from spatial_ai.phase20_external_buildings_and_instance_eval import reconstruct_room_blind_ifc_elements
def fingerprint(objects):
    h=hashlib.sha256()
    for obj in objects:
        h.update(obj['ifc_class'].encode())
        for k in ['verts','faces']:h.update(np.ascontiguousarray(obj[k]).tobytes())
    return h.hexdigest()
def run(name):
    p=np.load('inputs/'+name+'/vox.npy').astype(float)
    lo=p[:,:2].min(0); hi=p[:,:2].max(0)
    nx,ny=np.maximum(1,np.ceil((hi-lo)/8)).astype(int)
    candidates=[]
    for i in range(nx):
        for j in range(ny):
            x,y=lo+8*np.array([i,j])
            q=p[(p[:,0]>=x-.5)&(p[:,0]<=x+8.5)&(p[:,1]>=y-.5)&(p[:,1]<=y+8.5)]
            if len(q)<600:continue
            a,_=reconstruct_room_blind_ifc_elements(q,f'tile_{i}_{j}',use_concave=True,seed=42)
            candidates.extend(a)
            print(datetime.datetime.now(datetime.timezone.utc),name,i,j,len(q),len(a),flush=True)
    h=fingerprint(candidates)
    print(name,len(p),len(candidates),h,flush=True)
    if name=='TUB1':assert h=='26af62fa9c29e0ad47299d8359f562c970bd0b9406523d47f270c3220226e26d'
    Path('work/'+name+'.pkl').write_bytes(pickle.dumps(candidates))
if __name__=='__main__':
    for site in sys.argv[1:]:run(site)
