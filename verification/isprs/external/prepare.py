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
    if idx==3:z=base/'raw/pointcloud_cs3.txt'
    print(stamp(),idx,z.name,'start',flush=True)
    if idx in (3,6):
        import tempfile,shutil
        with tempfile.TemporaryDirectory(dir=d) as td:
            temp=Path(td)/'xyz.zip'
            with zipfile.ZipFile(temp,'w',compression=zipfile.ZIP_STORED) as target:
                if idx==3:
                    member='CaseStudy3/pointcloud_cs3.txt'
                    assert digest(z)=='4cbb0e115d80e6e2b551522a05336c84a75c4def3dc69f46f6f2a78bd3b6497f'
                    target.write(z,'coords.txt')
                    expected=10406389
                else:
                    import laspy
                    member='CaseStudy6/GraingerMuseum.las'
                    with zipfile.ZipFile(z) as archive:
                        assert archive.testzip() is None
                        with archive.open(member) as raw, (Path(td)/'points.las').open('wb') as out:
                            shutil.copyfileobj(raw,out,1024*1024)
                    with laspy.open(Path(td)/'points.las') as f, target.open('coords.txt','w',force_zip64=True) as dst:
                        expected=f.header.point_count
                        print('LAS',expected,f.header.scales,f.header.offsets,f.header.mins,f.header.maxs,flush=True)
                        for pts in f.chunk_iterator(250000):
                            xyz=np.column_stack((pts.x,pts.y,pts.z))
                            assert np.isfinite(xyz).all() and abs(xyz).max()<25000
                            np.savetxt(dst,xyz,fmt='%.17g')
            a,n=voxelize(temp,'coords.txt',.025,d/'vox.npy')
            assert n==expected
    else:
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
        member=m.filename
    assert len(a)>0 and np.isfinite(a).all() and abs(a).max()<25000
    np.save(d/'vox.npy',a.astype('f4'))
    info=dict(site=sites[idx-1],case=idx,files=[dict(name=p.name,bytes=p.stat().st_size,sha256=digest(p)) for p in (z,r)],member=member,
              records=n,voxels=len(a),lo=a.min(0).tolist(),hi=a.max(0).tolist(),vox_sha=digest(d/'vox.npy'))
    print(stamp(),info,flush=True)
    (d/'input.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':
    for i in map(int,sys.argv[1:]):prepare(i)
