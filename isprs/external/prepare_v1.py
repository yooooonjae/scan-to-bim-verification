"""Apply the study's original 25 mm voxelizer to each XYZ scan. Never extract paths from survey ZIPs."""
import sys, hashlib, zipfile, json, datetime, os, re, subprocess
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'analysis/code'))
from spatial_ai.phase38_cras_lab_external_eval import _stream_asc_zip_via_c_voxelizer as voxelize
sites=['TUB1','TUB2','Fire-Brigade','UVigo','UoM','GM']
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''): h.update(b)
    return h.hexdigest()
def paths(idx):
    prefix='CaseStudy%d_%s'%(idx,sites[idx-1])
    return (base/'raw'/(prefix+'.zip'),base/'raw'/(prefix+'_IFC.ifc'),base/'results'/sites[idx-1])
def prepare(idx):
    z,r,d=paths(idx)
    d.mkdir(exist_ok=True,parents=True)
    print(stamp(),idx,z.name,'start',flush=True)
    with zipfile.ZipFile(z) as file:
        print([(m.filename,m.file_size) for m in file.infolist()][:15])
        m=max((v for v in file.infolist() if '__MACOSX' not in v.filename),key=lambda a:a.file_size)
        with file.open(m) as src:
            first=src.read(512)
            print(m.filename,first[:140],flush=True)
            assert b'\0' not in first and len(first.splitlines()[0].split())>=3
        assert not any(c in m.filename for c in '?*[]')
        assert file.testzip() is None
    print(stamp(),'CRC OK',flush=True)
    a,n=voxelize(z,m.filename,.025,d/'vox.npy')
    assert len(a)>0 and np.isfinite(a).all() and abs(a).max()<25000
    np.save(d/'vox.npy',a.astype('f4'))
    info=dict(site=sites[idx-1],case=idx,files=[dict(name=p.name,bytes=p.stat().st_size,sha256=digest(p)) for p in (z,r)],member=m.filename,
              records=n,voxels=len(a),lo=a.min(0).tolist(),hi=a.max(0).tolist(),vox_sha=digest(d/'vox.npy'))
    print(stamp(),info,flush=True)
    (d/'input.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':
    for i in map(int,sys.argv[1:]):prepare(i)
